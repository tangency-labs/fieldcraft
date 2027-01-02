//! Equations of state in explicit dynamics against closed forms:
//!
//! - A piston driven at u_p into a column at rest: the state behind the shock is the one of the
//!   Rankine–Hugoniot conditions, p = p₀ + ρ₀ U_s u_p, V = 1 − u_p/U_s, with
//!   U_s = c₀ + s u_p for a Mie–Grüneisen material (M. A. Meyers, *Dynamic Behavior of
//!   Materials*, Wiley 1994, ch. 4–5) and U_s = ¼(γ+1)u_p + √((¼(γ+1)u_p)² + γp₀/ρ₀) for an ideal
//!   gas (H. W. Liepmann, A. Roshko, *Elements of Gasdynamics*, Wiley 1957, §2.13).
//! - Sod's shock tube: two gases at rest let go against each other, against the exact solution of
//!   its Riemann problem (G. A. Sod, J. Comput. Phys. 27(1):1–31, 1978,
//!   doi:10.1016/0021-9991(78)90023-2).
//! - A detonation from a rigid end, with the products a gas of constant γ (a JWL equation without
//!   its exponentials): behind the front at D t the Taylor wave falls from the Chapman–Jouguet
//!   pressure ρ₀D²/(γ + 1) to the products at rest from D t/2 back (G. I. Taylor, Proc. R. Soc. A
//!   200:235–247, 1950, doi:10.1098/rspa.1950.0014; W. Fickett, W. C. Davis, *Detonation*, 1979).
//! - A slow compression of an ideal gas is isentropic: p Vᵞ is constant.
//! - At small strain the elastic shear modulus with the bulk modulus ρ₀c₀².

use fieldcraft_explicit::{ExplicitResult, Limits, solve_explicit};
use fieldcraft_model::*;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Shape {
    Hex,
    Tet,
    PlaneStrain,
    PlaneStress,
}

const COPPER: Eos = Eos::MieGruneisen { sound_speed: 3940.0, slope: 1.489, gruneisen: 1.99, tension_limit: None };
const COPPER_DENSITY: f64 = 8930.0;
const GAS: Eos = Eos::IdealGas { gamma: 1.4, initial_pressure: 1e5 };
const GAS_DENSITY: f64 = 1.2;

fn material(eos: Eos, density: f64) -> Material {
    Material { eos: Some(eos), density: Some(density), ..Material::default() }
}

/// A column of `cells` cells along x from 0 to 1, held sideways and at x = 1, whose face x = 0
/// moves by `travel` at a constant speed over `end`.
fn column(shape: Shape, cells: usize, material: Material, travel: f64, end: f64) -> Model {
    let mut m = Model::default();
    let h = 1.0 / cells as f64;
    let solid = matches!(shape, Shape::Hex | Shape::Tet);
    let label = |c: [usize; 3]| (1 + c[0] + (cells + 1) * (c[1] + 2 * c[2])) as u32;
    for k in 0..if solid { 2 } else { 1 } {
        for j in 0..2 {
            for i in 0..=cells {
                m.set_node(label([i, j, k]), [i as f64 * h, j as f64 * h, k as f64 * h]).unwrap();
            }
        }
    }
    let corners = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
    let mut next = 1;
    for i in 0..cells {
        let at = |c: &[usize; 3]| label([i + c[0], c[1], c[2]]);
        match shape {
            Shape::Hex => {
                m.set_element(next, ElementKind::Hex8, corners.iter().map(at).collect()).unwrap();
                next += 1;
            }
            Shape::PlaneStrain | Shape::PlaneStress => {
                m.set_element(next, ElementKind::Quad4, corners.iter().take(4).map(at).collect()).unwrap();
                next += 1;
            }
            Shape::Tet => {
                // Kuhn's split of the cube; the odd permutations are turned to a positive volume.
                for (perm, odd) in
                    [([0, 1, 2], false), ([0, 2, 1], true), ([1, 0, 2], true), ([1, 2, 0], false), ([2, 0, 1], false), ([2, 1, 0], true)]
                {
                    let mut v = [[0usize; 3]; 4];
                    for s in 0..3 {
                        v[s + 1] = v[s];
                        v[s + 1][perm[s]] = 1;
                    }
                    if odd {
                        v.swap(1, 2);
                    }
                    m.set_element(next, ElementKind::Tet4, v.iter().map(at).collect()).unwrap();
                    next += 1;
                }
            }
        }
    }
    let all: Vec<u32> = m.elements().keys().copied().collect();
    m.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
    let nodes = |f: &dyn Fn([f64; 3]) -> bool| -> Vec<u32> { m.nodes().iter().filter(|(_, n)| f(n.xyz)).map(|(l, _)| *l).collect() };
    let (start, stop, every) = (nodes(&|x| x[0] == 0.0), nodes(&|x| x[0] == 1.0), nodes(&|_| true));
    for (name, list) in [("start", start), ("stop", stop), ("every", every)] {
        m.add_set(name, Set { nodes: list, ..Set::default() }).unwrap();
    }
    m.add_material("Stuff", material).unwrap();
    let integration = if shape == Shape::Tet { Integration::Full } else { Integration::Reduced };
    let formulation = Formulation { integration, ..Formulation::default() };
    let kind = match shape {
        Shape::Hex | Shape::Tet => SectionKind::Solid {},
        Shape::PlaneStrain => SectionKind::PlaneStrain { thickness: 1.0 },
        Shape::PlaneStress => SectionKind::PlaneStress { thickness: 1.0 },
    };
    m.add_section("all", Section { set: "all".into(), material: "Stuff".into(), kind, formulation, reference_point: None }).unwrap();
    let mut step = ExplicitDynamic::new(end);
    step.nonlinear_geometry = true;
    step.output_interval = Some(end);
    let mut s = Step::new("Push", Procedure::ExplicitDynamic(step));
    let sideways = [None, Some(0.0), solid.then_some(0.0), None, None, None];
    for (name, set, values) in [
        ("sideways", "every", sideways),
        ("piston", "start", [Some(travel), None, None, None, None, None]),
        ("wall", "stop", [Some(0.0), None, None, None, None, None]),
    ] {
        m.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(set.into()), values }).unwrap();
        s.boundary_conditions.insert(name.into());
    }
    m.add_step(s, None).unwrap();
    m
}

fn solve(m: &Model) -> ExplicitResult {
    let r = solve_explicit(m, None, &Limits::default()).unwrap();
    assert!(r.completed);
    r
}

/// The mean stress of the last frame over the elements that started between `from` and `to`.
fn mean_stress(r: &ExplicitResult, from: f64, to: f64) -> [f64; 6] {
    let stress = &r.frames.last().unwrap().stress;
    let n = stress.len() as f64;
    // Elements are numbered along the column.
    let part = &stress[(from * n) as usize..(to * n) as usize];
    let mut mean = [0.0; 6];
    for s in part {
        for (m, x) in mean.iter_mut().zip(s) {
            *m += x / part.len() as f64;
        }
    }
    mean
}

/// The length over the starting length of the stretch between nodes that started at `from` and `to`.
fn stretch(m: &Model, r: &ExplicitResult, from: f64, to: f64) -> f64 {
    let u = &r.frames.last().unwrap().displacement;
    let at = |x: f64| {
        let near = |l: &u32| (m.nodes()[l].xyz[0] - x).abs();
        let i = (0..r.nodes.len()).min_by(|a, b| near(&r.nodes[*a]).total_cmp(&near(&r.nodes[*b]))).unwrap();
        (m.nodes()[&r.nodes[i]].xyz[0], u[i][0])
    };
    let ((x0, u0), (x1, u1)) = (at(from), at(to));
    1.0 + (u1 - u0) / (x1 - x0)
}

/// A piston at `speed` until the shock is 0.6 along, against the jump conditions.
fn shock(shape: Shape, cells: usize, (eos, density): (Eos, f64), speed: f64, start: f64, shock_speed: f64, tolerance: f64) {
    let end = 0.6 / shock_speed;
    let m = column(shape, cells, material(eos.clone(), density), speed * end, end);
    let r = solve(&m);
    let (pressure, volume) = (start + density * shock_speed * speed, 1.0 - speed / shock_speed);
    let s = mean_stress(&r, 0.2, 0.4);
    let v = stretch(&m, &r, 0.2, 0.4);
    let balance = r.energy.relative_error(r.initial_kinetic);
    eprintln!("{} on {shape:?}: p {:.4e} vs {pressure:.4e}, V {v:.5} vs {volume:.5}; balance {balance:.1e}", eos.name(), -s[0]);
    for (k, x) in s.iter().take(3).enumerate() {
        assert!((-x / pressure - 1.0).abs() < tolerance, "{shape:?} σ{k}: {x} vs −{pressure}");
    }
    assert!((v / volume - 1.0).abs() < tolerance, "{shape:?}: {v} vs {volume}");
    // Ahead of the shock the column is still at rest under its starting pressure.
    let ahead = mean_stress(&r, 0.8, 0.95);
    assert!((-ahead[0] - start).abs() < 1e-3 * pressure, "{shape:?}: {ahead:?} ahead");
    assert!(balance < 0.02, "{shape:?}: {balance}");
}

#[test]
fn a_shock_in_copper_is_on_its_hugoniot() {
    let speed: f64 = 500.0;
    for shape in [Shape::Hex, Shape::Tet, Shape::PlaneStrain] {
        shock(shape, 100, (COPPER, COPPER_DENSITY), speed, 0.0, 3940.0 + 1.489 * speed, 0.02);
    }
}

/// The copper of [`COPPER`] by points one hundredth of the volume apart: f and g of its equation.
/// The straight lines between them are within 0.1 % of the shock's pressure.
#[test]
fn a_tabulated_copper_shocks_like_its_equation() {
    let points = (70..=120)
        .map(|i| {
            let volume = f64::from(i) / 100.0;
            let t = COPPER.terms(COPPER_DENSITY, volume).unwrap();
            EosPoint { volume, pressure: t.cold, energy_factor: t.thermal }
        })
        .collect();
    let eos = Eos::Table { points, initial_energy: 0.0, tension_limit: None };
    let speed: f64 = 500.0;
    shock(Shape::Hex, 100, (eos, COPPER_DENSITY), speed, 0.0, 3940.0 + 1.489 * speed, 0.02);
}

/// An element squeezed past the table's smallest volume stops the run, named.
#[test]
fn leaving_the_table_is_reported() {
    let point = |volume: f64, pressure: f64| EosPoint { volume, pressure, energy_factor: 0.0 };
    let eos = Eos::Table { points: vec![point(0.9, 1.4e10), point(1.0, 0.0), point(1.1, -1.4e10)], initial_energy: 0.0, tension_limit: None };
    let m = column(Shape::Hex, 2, material(eos, COPPER_DENSITY), 0.2, 0.01);
    let e = solve_explicit(&m, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("beyond its equation of state") && e.contains("Stuff"), "{e}");
}

/// A flat stretch of a table has no bulk modulus: what expands into it goes on, without a pressure.
#[test]
fn a_table_may_have_a_plateau() {
    let point = |volume: f64, pressure: f64| EosPoint { volume, pressure, energy_factor: 0.0 };
    let eos = Eos::Table { points: vec![point(0.9, 1.4e10), point(1.0, 0.0), point(1.5, 0.0)], initial_energy: 0.0, tension_limit: None };
    let r = solve(&column(Shape::Hex, 1, material(eos, COPPER_DENSITY), -0.02, 1e-4));
    assert!(mean_stress(&r, 0.0, 1.0).iter().all(|s| s.abs() < 1e-6), "{:?}", r.frames.last().unwrap().stress);
}

/// Shock heating: without the work of the bulk viscosity the gas would follow its isentrope.
#[test]
fn a_shock_in_a_gas_meets_the_jump_conditions() {
    let speed: f64 = 1000.0;
    let quarter = 0.25 * 2.4 * speed;
    let shock_speed = quarter + (quarter * quarter + 1.4e5_f64 / GAS_DENSITY).sqrt();
    shock(Shape::Hex, 200, (GAS, GAS_DENSITY), speed, 1e5, shock_speed, 0.03);
}

/// Sod's tube of unit length to t = 0.2: ρ = 1, p = 1 on the left, ρ = 0.125, p = 0.1 on the
/// right, γ = 1.4. Between the rarefaction and the shock the exact solution has p* = 0.30313 and
/// u* = 0.92745, with ρ = 0.42632 left of the contact and 0.26557 right of it.
#[test]
fn sods_shock_tube_has_the_exact_star_state() {
    let gas = |pressure: f64| Eos::IdealGas { gamma: 1.4, initial_pressure: pressure };
    let mut m = column(Shape::Hex, 200, material(gas(1.0), 1.0), 0.0, 0.2);
    m.add_material("Thin", material(gas(0.1), 0.125)).unwrap();
    // Elements are numbered along the column: the right half takes the thin gas.
    let half = |labels: std::ops::RangeInclusive<u32>| Set { elements: labels.collect(), ..Set::default() };
    m.replace_set("all", half(1..=100)).unwrap();
    m.add_set("right", half(101..=200)).unwrap();
    let left = m.sections()["all"].clone();
    m.add_section("right", Section { set: "right".into(), material: "Thin".into(), ..left }).unwrap();
    let r = solve(&m);
    let near = |what: &str, got: f64, want: f64| {
        eprintln!("Sod: {what} {got:.5} vs {want:.5}");
        assert!((got / want - 1.0).abs() < 0.02, "{what}: {got} vs {want}");
    };
    near("p* left", -mean_stress(&r, 0.43, 0.49)[0], 0.30313);
    near("p* right", -mean_stress(&r, 0.56, 0.78)[0], 0.30313);
    near("ρ left of the contact", 1.0 / stretch(&m, &r, 0.43, 0.49), 0.42632);
    near("ρ right of the contact", 0.125 / stretch(&m, &r, 0.56, 0.78), 0.26557);
    let middle = r.nodes.iter().position(|l| m.nodes()[l].xyz[0] == 0.5).unwrap();
    near("the contact's travel", r.frames.last().unwrap().displacement[middle][0], 0.92745 * 0.2);
}

/// D = 1, ρ₀ = 1 and γ = 3 to t = 0.8, lit at x = 0. The sound speed behind the front is
/// c = (γ − 1)/(γ + 1) x/t + D/(γ + 1) down to D/2, and p = p_CJ (c/c_CJ)^(2γ/(γ−1)), c_CJ = γD/(γ + 1).
#[test]
fn a_detonation_is_the_taylor_wave_behind_its_front() {
    let (gamma, end): (f64, f64) = (3.0, 0.8);
    let explosive = Eos::Jwl { a: 0.0, b: 0.0, r1: 1.0, r2: 1.0, omega: gamma - 1.0, initial_energy: 0.5 / (gamma * gamma - 1.0) };
    let front = 1.0 / (gamma + 1.0);
    let exact = |x: f64| {
        let sound = ((gamma - 1.0) * front * x / end + front).max(0.5);
        front * (sound / (gamma * front)).powf(2.0 * gamma / (gamma - 1.0))
    };
    for shape in [Shape::Hex, Shape::Tet, Shape::PlaneStrain] {
        let mut m = column(shape, 100, material(explosive.clone(), 1.0), 0.0, end);
        let mut step = m.step("Push").unwrap().clone();
        if let Procedure::ExplicitDynamic(e) = &mut step.procedure {
            // The column is thin: the front from its corner is plane to 0.02 % of the length from x = 0.5 on.
            e.detonations = vec![Detonation { point: [0.0; 3], time: 0.0 }];
        }
        m.replace_step(step).unwrap();
        let r = solve(&m);
        let mean = |from: f64, to: f64| -mean_stress(&r, from, to)[0];
        // The products at rest, then the wave up to near the front, by the elements' places now.
        let rest = mean(0.1, 0.3);
        let place = |x: f64| {
            let near = |l: &u32| (m.nodes()[l].xyz[0] - x).abs();
            let i = (0..r.nodes.len()).min_by(|a, b| near(&r.nodes[*a]).total_cmp(&near(&r.nodes[*b]))).unwrap();
            x + r.frames.last().unwrap().displacement[i][0]
        };
        let cells: Vec<f64> = (45..75).map(|i| f64::from(i) / 100.0).collect();
        let want = cells.iter().map(|x| exact(0.5 * (place(*x) + place(x + 0.01)))).sum::<f64>() / cells.len() as f64;
        let wave = mean(0.45, 0.75);
        let ahead = mean(0.88, 0.98);
        eprintln!("detonation on {shape:?}: at rest {rest:.5} vs {:.5}, wave {wave:.5} vs {want:.5}, ahead {ahead:.1e}", exact(0.0));
        assert!((rest / exact(0.0) - 1.0).abs() < 0.04, "{shape:?}: {rest}");
        assert!((wave / want - 1.0).abs() < 0.04, "{shape:?}: {wave} vs {want}");
        assert!(ahead.abs() < 1e-3 * front, "{shape:?}: {ahead} ahead of the front");
    }
}

#[test]
fn detonation_points_without_an_explosive_are_reported() {
    let mut m = column(Shape::Hex, 2, material(GAS, GAS_DENSITY), 0.0, 0.001);
    let mut step = m.step("Push").unwrap().clone();
    if let Procedure::ExplicitDynamic(e) = &mut step.procedure {
        e.detonations = vec![Detonation { point: [0.0; 3], time: 0.0 }];
    }
    m.replace_step(step).unwrap();
    let r = solve(&m);
    assert!(r.warnings.iter().any(|w| w.contains("light nothing")), "{:?}", r.warnings);
}

#[test]
fn a_slow_compression_of_a_gas_is_isentropic() {
    for shape in [Shape::Hex, Shape::Tet, Shape::PlaneStrain] {
        // Half the volume over about 170 transits of sound.
        let r = solve(&column(shape, 2, material(GAS, GAS_DENSITY), 0.5, 0.5));
        let s = mean_stress(&r, 0.0, 1.0);
        let want = 1e5 * 2.0_f64.powf(1.4);
        eprintln!("isentrope on {shape:?}: {:.5e} vs {want:.5e}", -s[0]);
        assert!((-s[0] / want - 1.0).abs() < 0.01, "{shape:?}: {s:?} vs {want}");
    }
}

/// Uniaxial strain: σ_xx = (K + 4G/3) ε and σ_yy = (K − 2G/3) ε with K = ρ₀c₀², not the elastic
/// constants' own bulk modulus.
#[test]
fn small_strain_takes_the_shear_modulus_and_the_bulk_modulus_of_the_equation() {
    let (young, poisson): (f64, f64) = (1.24e11, 0.34);
    let m = Material { elastic: Some(Elastic::Isotropic { young, poisson }), ..material(COPPER, COPPER_DENSITY) };
    let strain: f64 = 1e-5;
    // Some 390 transits of sound.
    let r = solve(&column(Shape::Hex, 2, m, strain, 0.1));
    let (bulk, shear) = (COPPER_DENSITY * 3940.0 * 3940.0, young / (2.0 * (1.0 + poisson)));
    let s = mean_stress(&r, 0.0, 1.0);
    for (got, want) in [(s[0], -(bulk + 4.0 * shear / 3.0) * strain), (s[1], -(bulk - 2.0 * shear / 3.0) * strain)] {
        assert!((got / want - 1.0).abs() < 0.02, "{got} vs {want}");
    }
}

#[test]
fn tension_stops_at_its_limit() {
    let limit: f64 = 1e9;
    let eos = Eos::MieGruneisen { sound_speed: 3940.0, slope: 1.489, gruneisen: 1.99, tension_limit: Some(limit) };
    let r = solve(&column(Shape::Hex, 2, material(eos, COPPER_DENSITY), -0.05, 0.01));
    let s = mean_stress(&r, 0.0, 1.0);
    assert!((s[0] / limit - 1.0).abs() < 1e-6, "{s:?}");
}

/// A stretch of 3 % in one increment, past where C₄ (V₁ − V₀)/2 = −1 leaves the equation without its limit no
/// solution: at the limit there is one.
#[test]
fn a_long_increment_still_stops_at_its_limit() {
    let fluid = Eos::Polynomial { c0: 0.0, c1: 1e6, c2: 0.0, c3: 0.0, c4: -100.0, c5: 0.0, c6: 0.0, initial_energy: 0.0, tension_limit: Some(0.0) };
    let r = solve(&column(Shape::Hex, 1, material(fluid, 1.0), -0.03, 1e-5));
    assert!(mean_stress(&r, 0.0, 1.0).iter().all(|s| s.abs() < 1e-9), "{:?}", mean_stress(&r, 0.0, 1.0));
}

#[test]
fn what_an_equation_of_state_cannot_take_is_refused() {
    let refused = |m: &Model, what: &str| {
        let e = solve_explicit(m, None, &Limits::default()).unwrap_err().to_string();
        assert!(e.contains(what), "{e}");
    };
    refused(&column(Shape::PlaneStress, 2, material(GAS, GAS_DENSITY), 0.1, 0.01), "plane strain");
    let mut linear = column(Shape::Hex, 2, material(GAS, GAS_DENSITY), 0.1, 0.01);
    let mut step = linear.step("Push").unwrap().clone();
    if let Procedure::ExplicitDynamic(e) = &mut step.procedure {
        e.nonlinear_geometry = false;
    }
    linear.replace_step(step).unwrap();
    refused(&linear, "nonlinear_geometry");
    let thermal = Thermal { conductivity: None, specific_heat: None, expansion: Some(Directional::Isotropic(1e-5)), reference_temperature: 293.0 };
    let m = Material { thermal: Some(thermal), ..material(GAS, GAS_DENSITY) };
    refused(&column(Shape::Hex, 2, m, 0.1, 0.01), "thermal expansion");
}

/// The heat of the bulk viscosity may take a state out of its equation of state on a run's last increment: here
/// C₄ + C₅μ + C₆μ² falls with the compression, so that heat softens the fluid until its bulk modulus is negative.
#[test]
fn a_state_the_viscosity_heats_out_of_its_equation_is_refused() {
    let fluid = || Eos::Polynomial { c0: 0.0, c1: 1e6, c2: 0.0, c3: 0.0, c4: 1.0, c5: -10.0, c6: 0.0, initial_energy: 0.0, tension_limit: None };
    let solved = |viscosity: BulkViscosity| {
        let mut m = column(Shape::Hex, 1, material(fluid(), 1.0), 0.05, 1e-5);
        let mut s = m.steps()[0].clone();
        if let Procedure::ExplicitDynamic(e) = &mut s.procedure {
            e.bulk_viscosity = viscosity;
        }
        m.remove_step("Push").unwrap();
        m.add_step(s, None).unwrap();
        solve_explicit(&m, None, &Limits::default())
    };
    assert!(solved(BulkViscosity { linear: 0.0, quadratic: 0.0 }).unwrap().completed);
    let e = solved(BulkViscosity { linear: 0.06, quadratic: 1.2 }).unwrap_err().to_string();
    assert!(e.contains("beyond its equation of state"), "{e}");
}
