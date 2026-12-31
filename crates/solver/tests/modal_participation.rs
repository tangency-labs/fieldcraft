//! Verification of 6-DOF modal participation factors, effective modal masses, rotational
//! inertia, and cumulative mass fractions against closed-form structural dynamics theory.
//!
//! References:
//! - A. K. Chopra, *Dynamics of Structures*, 5th ed., Pearson, 2017, §13.2.
//! - K.-J. Bathe, *Finite Element Procedures*, 2nd ed., 2014, §9.3, §10.2.
//! - R. D. Blevins, *Formulas for Natural Frequency and Mode Shape*, Krieger, 1979 (Euler–Bernoulli
//!   cantilever first bending mode effective modal mass = 0.6131015 M).

use fieldcraft_model::*;
use fieldcraft_solver::{
    Combination, FrequencyOptions, Limits, MassKind, PsdDamping, PsdInput, PsdInterpolation, SpectrumInput, solve_frequency, solve_psd,
    solve_spectrum,
};

/// Build a regular hex8 grid over `[x0, x0+a] × [y0, y0+b] × [z0, z0+c]`.
fn hex_box(model: &mut Model, origin: [f64; 3], size: [f64; 3], divs: [u32; 3]) {
    let (nx, ny, nz) = (divs[0], divs[1], divs[2]);
    let idx = |i: u32, j: u32, k: u32| -> u32 { 1 + i + (nx + 1) * (j + (ny + 1) * k) };
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                let x = origin[0] + size[0] * f64::from(i) / f64::from(nx);
                let y = origin[1] + size[1] * f64::from(j) / f64::from(ny);
                let z = origin[2] + size[2] * f64::from(k) / f64::from(nz);
                model.set_node(idx(i, j, k), [x, y, z]).unwrap();
            }
        }
    }
    let mut el = 1u32;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let nodes = vec![
                    idx(i, j, k),
                    idx(i + 1, j, k),
                    idx(i + 1, j + 1, k),
                    idx(i, j + 1, k),
                    idx(i, j, k + 1),
                    idx(i + 1, j, k + 1),
                    idx(i + 1, j + 1, k + 1),
                    idx(i, j + 1, k + 1),
                ];
                model.set_element(el, ElementKind::Hex8, nodes).unwrap();
                el += 1;
            }
        }
    }
}

/// A free rectangular solid block has 6 rigid-body modes that capture 100% of its translational
/// mass (M_x, M_y, M_z) and 100% of its rotational moments of inertia about the centre of mass
/// (I_xx = M (b² + c²)/12, I_yy = M (a² + c²)/12, I_zz = M (a² + b²)/12).
#[test]
fn free_block_captures_all_six_dof_mass_and_inertia() {
    let (a, b, c) = (3.0, 2.0, 1.0);
    let rho = 7.5;
    let mut model = Model::default();
    hex_box(&mut model, [1.0, 2.0, 3.0], [a, b, c], [3, 2, 2]);
    let elems: Vec<u32> = model.elements().keys().copied().collect();
    model.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
    model
        .add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: 1000.0, poisson: 0.3 }), density: Some(rho), ..Material::default() },
        )
        .unwrap();
    model
        .add_section(
            "solid",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    model.add_step(Step::new("Modes", Procedure::Frequency { modes: 6, min_hz: None, max_hz: None }), None).unwrap();

    let res = solve_frequency(&model, Some("Modes"), &FrequencyOptions { mass: MassKind::Consistent, shift: None }, &Limits::default()).unwrap();
    let expected_mass = rho * a * b * c;
    let expected_com = [1.0 + 0.5 * a, 2.0 + 0.5 * b, 3.0 + 0.5 * c];
    let expected_inertia = [expected_mass * (b * b + c * c) / 12.0, expected_mass * (a * a + c * c) / 12.0, expected_mass * (a * a + b * b) / 12.0];

    assert!((res.total_mass - expected_mass).abs() < 1e-11 * expected_mass);
    for d in 0..3 {
        assert!((res.total_mass_axis[d] - expected_mass).abs() < 1e-11 * expected_mass);
        assert!((res.center_of_mass[d] - expected_com[d]).abs() < 1e-11);
        assert!((res.total_inertia[d] - expected_inertia[d]).abs() < 1e-10 * expected_inertia[d]);
    }
    let cum = res.total_cumulative_mass_fraction();
    for (axis, &pct) in cum.iter().enumerate() {
        assert!((pct - 100.0).abs() < 1e-8, "axis {axis}: cumulative mass fraction {pct}% != 100%");
    }
}

/// Four-mass spring chain along X, Y, Z (12 DOFs): extracting all 12 modes captures exactly
/// 100% of total translational mass along each axis (∑ M_eff,i / M_total = 1.0 to machine precision).
#[test]
fn multi_dof_spring_mass_system_sums_to_total_mass() {
    let mut model = Model::default();
    model.add_step(Step::new("Modes", Procedure::Frequency { modes: 12, min_hz: None, max_hz: None }), None).unwrap();
    for i in 1..=5u32 {
        model.set_node(i, [f64::from(i - 1), 0.0, 0.0]).unwrap();
    }
    model.add_set("base", Set { nodes: vec![1], ..Set::default() }).unwrap();
    for (name, node) in [("m1", 2), ("m2", 3), ("m3", 4), ("m4", 5)] {
        model.add_set(name, Set { nodes: vec![node], ..Set::default() }).unwrap();
    }

    for (name, m) in [("m1", 2.0), ("m2", 3.0), ("m3", 5.0), ("m4", 4.0)] {
        model.add_mass(name, PointMass { target: Target::Set(name.into()), mass: Some(Mass::Isotropic(m)), inertia: None }).unwrap();
    }
    for (dir_name, dof, scale) in [("x", 1u8, 1.0), ("y", 2, 1.3), ("z", 3, 1.7)] {
        let dir = Direction::Dof(dof);
        for (idx, (a, b, k)) in [("base", "m1", 100.0), ("m1", "m2", 140.0), ("m2", "m3", 180.0), ("m3", "m4", 220.0)].into_iter().enumerate() {
            model
                .add_spring(
                    &format!("k{idx}_{dir_name}"),
                    Spring::Spring { first: Target::Set(a.into()), second: Some(Target::Set(b.into())), direction: dir, stiffness: k * scale },
                )
                .unwrap();
        }
    }
    model.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    model.set_boundary_condition_active("Modes", "fix", true).unwrap();

    let res = solve_frequency(&model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    assert_eq!(res.modes.len(), 12);
    assert!((res.total_mass - 14.0).abs() < 1e-12);
    let cum = res.total_cumulative_mass_fraction();
    for (axis, &pct) in cum.iter().enumerate().take(3) {
        assert!((pct - 100.0).abs() < 1e-9, "axis {axis}: cumulative {pct}% != 100%");
    }
    let history = res.cumulative_mass_fraction();
    for w in history.windows(2) {
        for (axis, (&prev, &next)) in w[0].iter().zip(&w[1]).enumerate() {
            assert!(next + 1e-12 >= prev, "cumulative fraction decreased on axis {axis}");
        }
    }
}

/// Uniform Euler–Bernoulli cantilever beam: first bending mode effective modal mass matches
/// the exact continuum fraction 0.6131015 M (Chopra §13.2 / Blevins) and cumulative mass across
/// modes approaches 100%.
#[test]
fn cantilever_beam_first_mode_effective_mass_matches_euler_bernoulli() {
    let length = 10.0;
    let n_elem = 20u32;
    let dx = length / f64::from(n_elem);
    let mut model = Model::default();
    model.add_step(Step::new("Modes", Procedure::Frequency { modes: 24, min_hz: None, max_hz: None }), None).unwrap();
    for i in 0..=n_elem {
        model.set_node(i + 1, [f64::from(i) * dx, 0.0, 0.0]).unwrap();
    }
    let mut elems = Vec::new();
    for i in 1..=n_elem {
        model.set_element(i, ElementKind::Beam2, vec![i, i + 1]).unwrap();
        elems.push(i);
    }
    model.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
    model.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
    model
        .add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: 2.0e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
        )
        .unwrap();
    // Rectangular cross-section (width 0.6 along Y, height 0.4 along Z): Z-bending is strictly
    // lowest while axial modes also fall within the first 24 modes.
    let profile = BeamProfile::Rectangle { width: 0.6, height: 0.4 };
    model
        .add_section(
            "beam",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Beam { profile, orientation: [0.0, 1.0, 0.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    model.set_boundary_condition_active("Modes", "clamp", true).unwrap();

    let res = solve_frequency(&model, Some("Modes"), &FrequencyOptions { mass: MassKind::Consistent, shift: None }, &Limits::default()).unwrap();
    let expected_mass = 7850.0 * 0.6 * 0.4 * length;
    assert!((res.total_mass - expected_mass).abs() < 1e-10 * expected_mass);

    // Exact Euler–Bernoulli first cantilever mode effective mass ratio: 0.61310153 (61.310%).
    let frac0 = res.mode_mass_fraction(&res.modes[0]);
    assert!((frac0[2] - 61.310153).abs() < 0.5, "1st Z-bending mode effective mass fraction = {:.4}% (expected 61.310%)", frac0[2]);
    // Cumulative mass across 24 modes captures > 90% in Z, Y, and X.
    let cum = res.total_cumulative_mass_fraction();
    assert!(cum[2] > 94.0, "Z cumulative mass {:.2}% too low", cum[2]);
    assert!(cum[1] > 92.0, "Y cumulative mass {:.2}% too low", cum[1]);
    assert!(cum[0] > 90.0, "X cumulative mass {:.2}% too low", cum[0]);
}

/// SDOF spring–mass oscillator under white-noise base-acceleration PSD verified against closed-form
/// Miles' equation (Miles 1954; Crandall & Mark 1963):
///   x_rms = sqrt(π f_n S_0 / (4 ζ (2π f_n)⁴))
/// Tested in both SI `(m/s²)²/Hz` and `g²/Hz` units.
#[test]
fn sdof_white_noise_psd_matches_miles_equation() {
    let mass: f64 = 2.5;
    let stiffness: f64 = 10_000.0;
    let fn_exact = (stiffness / mass).sqrt() / (2.0 * std::f64::consts::PI);
    let zeta = 0.02;
    let s0_si = 4.0; // (m/s²)²/Hz

    let mut model = Model::default();
    model.add_step(Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None }), None).unwrap();
    model.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    model.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    model.add_set("base", Set { nodes: vec![1], ..Set::default() }).unwrap();
    model.add_set("mass", Set { nodes: vec![2], ..Set::default() }).unwrap();
    model.add_mass("m", PointMass { target: Target::Set("mass".into()), mass: Some(Mass::Isotropic(mass)), inertia: None }).unwrap();
    model
        .add_spring(
            "kx",
            Spring::Spring { first: Target::Set("base".into()), second: Some(Target::Set("mass".into())), direction: Direction::Dof(1), stiffness },
        )
        .unwrap();
    model.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    model
        .add_boundary_condition(
            "guide",
            BoundaryCondition::Displacement { target: Target::Set("mass".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
        )
        .unwrap();
    model.set_boundary_condition_active("Modes", "fix", true).unwrap();
    model.set_boundary_condition_active("Modes", "guide", true).unwrap();

    let freq = solve_frequency(&model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let omega_n = 2.0 * std::f64::consts::PI * fn_exact;
    let miles_x_rms = (std::f64::consts::PI * fn_exact * s0_si / (4.0 * zeta * omega_n.powi(4))).sqrt();

    let psd_si = solve_psd(
        &model,
        &freq,
        &PsdInput {
            direction: [1.0, 0.0, 0.0],
            damping: PsdDamping::Uniform(zeta),
            table: vec![[0.01, s0_si], [200.0, s0_si]],
            interpolation: PsdInterpolation::LogLog,
            max_modes: None,
        },
        &Limits::default(),
    )
    .unwrap();

    let idx = psd_si.nodes.binary_search(&2).unwrap();
    let x1 = psd_si.displacement_1sigma[idx][0];
    let x3 = psd_si.displacement_3sigma[idx][0];
    let rel_err = (x1 - miles_x_rms).abs() / miles_x_rms;
    assert!(rel_err < 1e-3, "Miles error {rel_err:.4e}: ours {x1:.8e} vs exact {miles_x_rms:.8e}");
    assert!((x3 - 3.0 * x1).abs() < 1e-14 * x3);
    assert!((psd_si.displacement_mag_1sigma[idx] - x1).abs() < 1e-14 * x1);

    // Same excitation converted from G²/Hz via `fieldcraft_model::units` must agree identically.
    let g0 = fieldcraft_model::units::STANDARD_GRAVITY;
    let s0_g2_to_si = fieldcraft_model::units::Typed::new(s0_si / (g0 * g0), "G²/Hz").si(fieldcraft_model::units::Quantity::AccelerationPsd).unwrap();
    let psd_g = solve_psd(
        &model,
        &freq,
        &PsdInput {
            direction: [1.0, 0.0, 0.0],
            damping: PsdDamping::Uniform(zeta),
            table: vec![[0.01, s0_g2_to_si], [200.0, s0_g2_to_si]],
            interpolation: PsdInterpolation::LogLog,
            max_modes: None,
        },
        &Limits::default(),
    )
    .unwrap();
    assert!((psd_g.displacement_1sigma[idx][0] - x1).abs() < 1e-12 * x1);
}

/// A hex8 bar of length `l`, side `h` and modulus `young`, clamped at x = 0, with the mass `tip` at its end guided
/// along X: one degree of freedom, with a uniform strain. The frequency step is `Modes`.
fn tip_mass_bar(l: f64, h: f64, young: f64, tip: f64) -> Model {
    let mut model = Model::default();
    hex_box(&mut model, [0.0, 0.0, 0.0], [l, h, h], [1, 1, 1]);
    let elems: Vec<u32> = model.elements().keys().copied().collect();
    let root_nodes: Vec<u32> = model.nodes().iter().filter(|(_, p)| p.xyz[0] < 1e-9).map(|(id, _)| *id).collect();
    let tip_nodes: Vec<u32> = model.nodes().iter().filter(|(_, p)| (p.xyz[0] - l).abs() < 1e-9).map(|(id, _)| *id).collect();
    model.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
    model.add_set("root", Set { nodes: root_nodes, ..Set::default() }).unwrap();
    model.add_set("tip", Set { nodes: tip_nodes, ..Set::default() }).unwrap();
    // Negligible bar density so tip mass dominates (pure axial SDOF with uniform strain).
    model
        .add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.0 }), density: Some(1e-3), ..Material::default() })
        .unwrap();
    model
        .add_section(
            "solid",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    model.add_mass("tip_m", PointMass { target: Target::Set("tip".into()), mass: Some(Mass::Isotropic(tip / 4.0)), inertia: None }).unwrap();
    model.add_step(Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None }), None).unwrap();
    model.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    model
        .add_boundary_condition(
            "guide",
            BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
        )
        .unwrap();
    model.set_boundary_condition_active("Modes", "clamp", true).unwrap();
    model.set_boundary_condition_active("Modes", "guide", true).unwrap();
    model
}

/// Uniaxial solid hex8 bar with a dominant tip mass (effectively SDOF along X):
/// 1σ RMS axial and von Mises stress match E * x_rms / L from Miles' equation.
#[test]
fn solid_bar_tip_mass_psd_stress_matches_miles() {
    let (l, h, e_mod, tip_mass, zeta, s0) = (2.0, 0.2, 1.0e8, 100.0, 0.02, 2.0);
    let model = tip_mass_bar(l, h, e_mod, tip_mass);
    let freq = solve_frequency(&model, Some("Modes"), &FrequencyOptions { mass: MassKind::Lumped, shift: None }, &Limits::default()).unwrap();
    let fn_hz = freq.modes[0].frequency;
    let omega_n = 2.0 * std::f64::consts::PI * fn_hz;
    let miles_x = (std::f64::consts::PI * fn_hz * s0 / (4.0 * zeta * omega_n.powi(4))).sqrt();
    let miles_sigma = e_mod * miles_x / l;

    let psd = solve_psd(
        &model,
        &freq,
        &PsdInput {
            direction: [1.0, 0.0, 0.0],
            damping: PsdDamping::Uniform(zeta),
            table: vec![[0.01, s0], [1000.0, s0]],
            interpolation: PsdInterpolation::LogLog,
            max_modes: Some(1),
        },
        &Limits::default(),
    )
    .unwrap();
    let vm1 = psd.von_mises_1sigma[0];
    let vm3 = psd.von_mises_3sigma[0];
    let rel = (vm1 - miles_sigma).abs() / miles_sigma;
    assert!(rel < 2e-3, "von Mises 1σ error {rel:.4e}: ours {vm1:.4e} vs Miles {miles_sigma:.4e}");
    assert!((vm3 - 3.0 * vm1).abs() < 1e-12 * vm3);
}

fn spectrum(combination: Combination, zeta: f64, table: Vec<[f64; 2]>) -> SpectrumInput {
    SpectrumInput {
        direction: [1.0, 0.0, 0.0],
        damping: PsdDamping::Uniform(zeta),
        table,
        interpolation: PsdInterpolation::LogLog,
        combination,
        max_modes: None,
    }
}

/// A two-storey shear building, equal masses m on equal springs k from the base, under a flat
/// spectrum S_a. Its modes are known in closed form: ω² = (3 ∓ √5)/2 k/m, with the shapes (1, g) and (1, −1/g), g
/// the golden ratio (Chopra 2017, §13.8 for the method). The peak displacements and the base shear are the SRSS and the
/// CQC of the modes', and all of the mass moves.
#[test]
fn a_shear_building_answers_a_flat_spectrum_as_its_closed_form() {
    let (m, k, sa, zeta) = (4.0f64, 9.0e4f64, 3.0f64, 0.05f64);
    let mut model = Model::default();
    model.add_step(Step::new("Modes", Procedure::Frequency { modes: 2, min_hz: None, max_hz: None }), None).unwrap();
    for (label, name) in [(1, "base"), (2, "first"), (3, "second")] {
        model.set_node(label, [f64::from(label), 0.0, 0.0]).unwrap();
        model.add_set(name, Set { nodes: vec![label], ..Set::default() }).unwrap();
    }
    model.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    model.set_boundary_condition_active("Modes", "fix", true).unwrap();
    for (below, floor) in [("base", "first"), ("first", "second")] {
        let target = || Target::Set(floor.into());
        model.add_mass(floor, PointMass { target: target(), mass: Some(Mass::Isotropic(m)), inertia: None }).unwrap();
        let spring = Spring::Spring { first: Target::Set(below.into()), second: Some(target()), direction: Direction::Dof(1), stiffness: k };
        model.add_spring(floor, spring).unwrap();
        let guide = BoundaryCondition::Displacement { target: target(), values: [None, Some(0.0), Some(0.0), None, None, None] };
        model.add_boundary_condition(floor, guide).unwrap();
        model.set_boundary_condition_active("Modes", floor, true).unwrap();
    }
    let freq = solve_frequency(&model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();

    let golden = 0.5 * (1.0 + 5.0f64.sqrt());
    // Per mode: ω², and the displacements of the floors and the base shear at its peak.
    let mode = |square: f64, g: f64| {
        let w2 = square * k / m;
        let top = (1.0 + g) / (1.0 + g * g) * sa / w2;
        (w2, [top, g * top, m * (1.0 + g) * (1.0 + g) / (1.0 + g * g) * sa])
    };
    let (w1, one) = mode(0.5 * (3.0 - 5.0f64.sqrt()), golden);
    let (w2, two) = mode(0.5 * (3.0 + 5.0f64.sqrt()), -1.0 / golden);
    let q = (w2 / w1).sqrt();
    // Equal damping: Der Kiureghian 1981, eq. 22.
    let rho = 8.0 * zeta * zeta * (1.0 + q) * q.powf(1.5) / ((1.0 - q * q).powi(2) + 4.0 * zeta * zeta * q * (1.0 + q) * (1.0 + q));
    for (combination, rho) in [(Combination::Srss, 0.0), (Combination::Cqc, rho)] {
        let r = solve_spectrum(&model, &freq, &spectrum(combination, zeta, vec![[0.1, sa], [1000.0, sa]]), &Limits::default()).unwrap();
        let at = |label: u32| r.displacement[r.nodes.binary_search(&label).unwrap()][0];
        let got = [at(2), at(3), r.base_force];
        for ((got, a), b) in got.into_iter().zip(one).zip(two) {
            let want = (a * a + b * b + 2.0 * rho * a * b).sqrt();
            assert!((got - want).abs() < 1e-8 * want, "{combination:?}: {got} for {want}");
        }
        assert!((r.mass_fraction - 1.0).abs() < 1e-8 && r.warnings.is_empty(), "{r:?}");
        // The base stays with the ground.
        assert_eq!(at(1), 0.0);
    }

    // One mode moves (1 + g)²/(1 + g²)/2 = 94.7 % of the mass; along Y nothing does, and both beyond the table.
    let few = SpectrumInput { max_modes: Some(1), ..spectrum(Combination::Cqc, zeta, vec![[0.1, sa], [1000.0, sa]]) };
    let r = solve_spectrum(&model, &freq, &few, &Limits::default()).unwrap();
    assert!(r.modes.len() == 1 && (r.mass_fraction - 0.5 * (1.0 + golden).powi(2) / (1.0 + golden * golden)).abs() < 1e-8, "{r:?}");
    let across = SpectrumInput { direction: [0.0, 1.0, 0.0], ..spectrum(Combination::Cqc, zeta, vec![[0.1, sa], [0.2, sa]]) };
    let r = solve_spectrum(&model, &freq, &across, &Limits::default()).unwrap();
    assert!(r.warnings.len() == 2 && r.mass_fraction < 1e-12, "{r:?}");
}

/// The bar with a tip mass is one oscillator: its strain is S_a/ω² over its length, with a spectrum read between
/// its points on a log–log line.
#[test]
fn a_tip_mass_bar_takes_the_spectrum_as_a_static_strain() {
    let (l, h, young) = (2.0, 0.2, 1.0e8);
    let model = tip_mass_bar(l, h, young, 100.0);
    let freq = solve_frequency(&model, Some("Modes"), &FrequencyOptions { mass: MassKind::Lumped, shift: None }, &Limits::default()).unwrap();
    let hz = freq.modes[0].frequency;
    let omega = 2.0 * std::f64::consts::PI * hz;
    // S_a = 2 f between the points: a straight line on both scales.
    let table = vec![[0.5 * hz, hz], [3.0 * hz, 6.0 * hz]];
    let r = solve_spectrum(&model, &freq, &spectrum(Combination::Cqc, 0.02, table.clone()), &Limits::default()).unwrap();
    let want = young * 2.0 * hz / (omega * omega) / l;
    let (stress, von_mises) = (r.stress.unwrap(), r.von_mises.unwrap());
    for (s, v) in stress.iter().zip(&von_mises) {
        assert!((v - want).abs() < 1e-3 * want && (s[0] - want).abs() < 1e-3 * want, "{v}, {s:?} for {want}");
    }

    // Unusable inputs are refused.
    let good = spectrum(Combination::Cqc, 0.02, table);
    for bad in [
        SpectrumInput { direction: [0.0; 3], ..good.clone() },
        SpectrumInput { damping: PsdDamping::Uniform(0.0), ..good.clone() },
        SpectrumInput { damping: PsdDamping::PerMode(Vec::new()), ..good.clone() },
        SpectrumInput { table: vec![[1.0, 1.0]], ..good.clone() },
        SpectrumInput { table: vec![[1.0, -1.0], [2.0, 1.0]], ..good.clone() },
        SpectrumInput { table: vec![[1.0, 1e308], [2.0, 1e308]], ..good.clone() },
        SpectrumInput { max_modes: Some(0), ..good.clone() },
    ] {
        assert!(solve_spectrum(&model, &freq, &bad, &Limits::default()).is_err(), "{bad:?}");
    }
}
