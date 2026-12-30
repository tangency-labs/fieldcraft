//! Converging and diverging shocks in an ideal gas against their exact solutions, on one row of
//! axisymmetric `quad4` elements along the radius:
//!
//! - **Noh's problem** (W. F. Noh, J. Comput. Phys. 72(1):78–120, 1987,
//!   doi:10.1016/0021-9991(87)90074-X): a cold gas of density 1 falls towards the axis at speed 1. A
//!   shock runs out from the axis at (γ − 1)/2; behind it the gas is at rest with
//!   ρ = ((γ + 1)/(γ − 1))² and p = ½ (γ − 1) ρ.
//! - **Sedov's blast** (L. I. Sedov, *Similarity and Dimensional Methods in Mechanics*, Academic
//!   Press 1959, ch. IV): an energy E per length released on the axis of a cold gas of density ρ₀
//!   drives a shock at R = (E t²/(α ρ₀))^¼, with p = 2ρ₀U²/(γ + 1) behind it, U = R/2t. Integrating
//!   the similarity equations inwards from the shock gives α = 0.98407 and a pressure on the axis of
//!   0.3729 of the shock's for γ = 1.4 (J. R. Kamm, F. X. Timmes, *On Efficient Generation of
//!   Numerically Robust Sedov Solutions*, LA-UR-07-2849, 2007, have R = 0.75 at t = 1 for
//!   E = 0.311357).

use std::f64::consts::PI;

use fieldcraft_explicit::{ExplicitResult, Limits, solve_explicit};
use fieldcraft_model::*;

/// `cells` cells from the axis to `radius` that move along the radius only. They are tall, so their
/// width alone sets the time increment and the viscosity. The first cell is of `core`.
fn row(cells: usize, radius: f64, [core, rest]: [Eos; 2], end: f64) -> Model {
    let mut m = Model::default();
    let (h, tall) = (radius / cells as f64, 0.25 * radius);
    let label = |i: usize, j: usize| (1 + i + j * (cells + 1)) as u32;
    for j in 0..2 {
        for i in 0..=cells {
            m.set_node(label(i, j), [i as f64 * h, j as f64 * tall, 0.0]).unwrap();
        }
    }
    for i in 0..cells {
        m.set_element(1 + i as u32, ElementKind::Quad4, vec![label(i, 0), label(i + 1, 0), label(i + 1, 1), label(i, 1)]).unwrap();
    }
    let all: Vec<u32> = m.nodes().keys().copied().collect();
    let (axis, off): (Vec<u32>, Vec<u32>) = all.iter().copied().partition(|l| m.nodes()[l].xyz[0] == 0.0);
    for (name, nodes) in [("all", all), ("axis", axis), ("off", off)] {
        m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    }
    for (name, elements, eos) in [("core", vec![1], core), ("rest", (2..=cells as u32).collect(), rest)] {
        m.add_set(name, Set { elements, ..Set::default() }).unwrap();
        m.add_material(name, Material { eos: Some(eos), density: Some(1.0), ..Material::default() }).unwrap();
        let section = Section {
            set: name.into(),
            material: name.into(),
            kind: SectionKind::Axisymmetric { twist: false },
            formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
            reference_point: None,
        };
        m.add_section(name, section).unwrap();
    }
    let mut settings = ExplicitDynamic::new(end);
    settings.output_interval = Some(end);
    let mut step = Step::new("Run", Procedure::ExplicitDynamic(settings));
    for (name, set, values) in
        [("flat", "all", [None, Some(0.0), None, None, None, None]), ("axis", "axis", [Some(0.0), None, None, None, None, None])]
    {
        m.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(set.into()), values }).unwrap();
        step.boundary_conditions.insert(name.into());
    }
    m.add_step(step, None).unwrap();
    m
}

/// Per cell at the end: the radius of its middle, its density and its pressure.
fn cells(m: &Model, r: &ExplicitResult) -> Vec<[f64; 3]> {
    let last = r.frames.last().unwrap();
    let count = last.stress.len();
    let place = |label: usize| {
        let i = r.nodes.iter().position(|l| *l as usize == label).unwrap();
        let x = m.nodes()[&r.nodes[i]].xyz[0];
        (x, x + last.displacement[i][0])
    };
    (0..count)
        .map(|i| {
            let ((a, now_a), (b, now_b)) = (place(1 + i), place(2 + i));
            let s = last.stress[i];
            [0.5 * (now_a + now_b), (b * b - a * a) / (now_b * now_b - now_a * now_a), -(s[0] + s[1] + s[2]) / 3.0]
        })
        .collect()
}

fn mean(values: impl Iterator<Item = f64>) -> f64 {
    let (n, sum) = values.fold((0.0, 0.0), |(n, sum), v| (n + 1.0, sum + v));
    sum / n
}

#[test]
fn a_gas_falling_on_its_axis_stops_behind_nohs_shock() {
    let (gamma, end) = (5.0 / 3.0, 0.6);
    // Cold: a pressure of a millionth stands for none.
    let cold = Eos::IdealGas { gamma, initial_pressure: 1e-6 };
    let mut m = row(400, 1.0, [cold.clone(), cold], end);
    let mut step = m.step("Run").unwrap().clone();
    if let Procedure::ExplicitDynamic(e) = &mut step.procedure {
        e.initial_velocities = vec![InitialVelocity { set: "off".into(), velocity: [-1.0, 0.0, 0.0] }];
    }
    m.replace_step(step).unwrap();
    let r = solve_explicit(&m, None, &Limits::default()).unwrap();
    let cells = cells(&m, &r);
    // Away from the axis, where the start of the shock leaves the gas too hot (Noh's wall heating).
    let behind = || cells.iter().filter(|c| c[0] > 0.06 && c[0] < 0.16);
    let (density, pressure) = (mean(behind().map(|c| c[1])), mean(behind().map(|c| c[2])));
    let front = cells.iter().rev().find(|c| c[2] > 0.5 * 16.0 / 3.0).unwrap()[0];
    let balance = r.energy.relative_error(r.initial_kinetic);
    eprintln!("Noh: ρ {density:.3} vs 16, p {pressure:.4} vs {:.4}, front {front:.4} vs 0.2, balance {balance:.1e}", 16.0 / 3.0);
    assert!((density / 16.0 - 1.0).abs() < 0.04, "{density}");
    assert!((pressure / (16.0 / 3.0) - 1.0).abs() < 0.03, "{pressure}");
    assert!((front / 0.2 - 1.0).abs() < 0.03, "{front}");
    assert!(balance < 0.02, "{balance}");
}

#[test]
fn a_line_blast_grows_as_sedovs() {
    let (gamma, end, radius, count): (f64, f64, f64, usize) = (1.4, 1.0, 1.2, 100);
    let energy = 0.984_07 * 0.75_f64.powi(4);
    let h = radius / count as f64;
    let core = Eos::IdealGas { gamma, initial_pressure: (gamma - 1.0) * energy / (PI * h * h) };
    let cold = Eos::IdealGas { gamma, initial_pressure: 1e-6 };
    let mut m = row(count, radius, [core, cold], end);
    // The core more than doubles its volume in its first few increments at the default scale, which
    // loses 7 % of the energy; at 0.2 of the critical increment 1 %, 0.3 % of the radius.
    let mut step = m.step("Run").unwrap().clone();
    if let Procedure::ExplicitDynamic(e) = &mut step.procedure {
        e.dt_scale = 0.2;
        // The coefficients 0.06 and 1.5 (Wilkins 1980) go with the cell's width. The length here is that of a fluid's frequency
        // bound, 1/√3 of it: the linear term takes √3 times its coefficient and the quadratic one 3 times for the same pressure.
        e.bulk_viscosity = BulkViscosity { linear: 0.06 * 3.0_f64.sqrt(), quadratic: 1.5 * 3.0 };
    }
    m.replace_step(step).unwrap();
    let r = solve_explicit(&m, None, &Limits::default()).unwrap();
    let cells = cells(&m, &r);
    let shock = 2.0 / (gamma + 1.0) * (0.5_f64 * 0.75).powi(2);
    let most = cells.iter().map(|c| c[2]).fold(0.0, f64::max);
    let front = cells.iter().rev().find(|c| c[2] > 0.5 * most).unwrap()[0];
    let centre = mean(cells.iter().filter(|c| c[0] < 0.25).map(|c| c[2]));
    eprintln!("Sedov: front {front:.4} vs 0.75, pressure behind it {most:.4} vs {shock:.4}, near the axis {centre:.4} vs {:.4}", 0.3729 * shock);
    assert!((front / 0.75 - 1.0).abs() < 0.015, "{front}");
    // The viscosity spreads the front over a few cells, which cuts its peak.
    assert!(most < 1.02 * shock && most > 0.92 * shock, "{most} vs {shock}");
    assert!((centre / (0.3729 * shock) - 1.0).abs() < 0.06, "{centre} vs {}", 0.3729 * shock);
}
