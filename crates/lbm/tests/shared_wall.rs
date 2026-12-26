//! Two fluids side by side with a wall between them (`shared.rs`), against closed forms: our own analytic models, no external
//! decks.
mod common;

use common::*;
use fieldcraft_lbm::shared::prepare;
use fieldcraft_lbm::{Flow, Limits, Obstacle, Setup, SharedWall, SharedWallSetup, run_shared, solve_shared};
use fieldcraft_model::{
    BoxFace, Directional, FaceCondition, Fluid, FluidDomain, FluidThermal, Material, Model, Outflow, Procedure, Profile, Steady, Step, Thermal,
    ThermalCondition,
};

const PERIODIC: FaceCondition = FaceCondition::Periodic {};

/// ρ, ν, c and k of the two fluids: ρ c differs 20 times, k 40 times.
const LIGHT: [f64; 4] = [1.0, 1e-3, 50.0, 0.05];
const HEAVY: [f64; 4] = [50.0, 2e-3, 20.0, 2.0];

fn fluid([density, nu, c, k]: [f64; 4]) -> Material {
    Material {
        density: Some(density),
        fluid: Some(Fluid::Newtonian { viscosity: nu * density }),
        thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(k)), specific_heat: Some(c), ..Default::default() }),
        ..Material::default()
    }
}

/// Domains `Low` (fluid `a`) and `High` (fluid `b`), each solved by a step of its name.
fn pair(a: [f64; 4], b: [f64; 4], [mut low, mut high]: [FluidDomain; 2], procedure: &Procedure) -> Model {
    let mut m = Model::default();
    m.add_material("A", fluid(a)).unwrap();
    m.add_material("B", fluid(b)).unwrap();
    add_solid_material(&mut m, "Solid", 8.0, [0.3; 3], 50.0);
    (low.material, high.material) = ("A".into(), "B".into());
    for (name, d) in [("Low", low), ("High", high)] {
        m.add_fluid_domain(name, d).unwrap();
        let mut p = procedure.clone();
        if let Procedure::Fluid { domain, .. } = &mut p {
            *domain = name.into();
        }
        m.add_step(Step::new(name, p), None).unwrap();
    }
    m
}

fn held(celsius: f64) -> ThermalCondition {
    ThermalCondition::Temperature { value: kelvin(celsius) }
}

/// A column of two cells squared from `y[0]` to `y[1]`, periodic along x and z, adiabatic.
fn column(y: [f64; 2], h: f64) -> FluidDomain {
    let mut d = domain([0.0, y[0], 0.0], [2.0 * h, y[1], 2.0 * h], h);
    for f in [&mut d.faces.x_min, &mut d.faces.x_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = PERIODIC;
    }
    d.thermal = Some(FluidThermal::default());
    d
}

fn wall(conductance: f64) -> SharedWallSetup {
    SharedWallSetup { face: BoxFace::YMax, conductance }
}

fn heat(d: &mut FluidDomain) -> &mut FluidThermal {
    d.thermal.as_mut().unwrap()
}

/// 100 K across two resting fluids and the wall: P / A = ΔT / (L_a/k_a + 1/G + L_b/k_b), and the wall's sides at the
/// temperatures that flux gives. With a plate of k 0.3 resolved in either domain, its t/k is one more resistance in the row.
fn conducts_in_series(cases: &[(f64, Option<usize>)]) {
    let h = 0.125;
    let area = (2.0 * h) * (2.0 * h);
    for &(conductance, plate) in cases {
        let mut domains = [column([0.0, 1.0], h), column([1.0, 2.5], h)];
        heat(&mut domains[0]).faces.y_min = held(100.0);
        heat(&mut domains[1]).faces.y_max = held(0.0);
        let mut obstacles: [Vec<Obstacle>; 2] = [vec![], vec![]];
        let mut layers = [[1.0, 0.0], [1.5, 0.0]];
        if let Some(side) = plate {
            let slab = if side == 1 { [1.0, 1.5] } else { [0.5, 1.0] };
            obstacles[side].push(slab_obstacle(slab));
            domains[side].obstacles = vec!["Slab".into()];
            heat(&mut domains[side]).solids = vec![conducting("Slab", 0.0)];
            layers[side] = [layers[side][0] - 0.5, 0.5];
        }
        let m = pair(LIGHT, HEAVY, domains, &step(1.5e4, 0.5, None));
        let r = solve_shared(&m, ["Low", "High"], [&obstacles[0], &obstacles[1]], wall(conductance), &Limits::default()).unwrap();
        let resistance = [layers[0][0] / LIGHT[3] + layers[0][1] / 0.3, layers[1][0] / HEAVY[3] + layers[1][1] / 0.3];
        let q = 100.0 / (resistance[0] + 1.0 / conductance + resistance[1]);
        let sides = [kelvin(100.0 - q * resistance[0]), kelvin(q * resistance[1])];
        println!("G {conductance}, plate in {plate:?}: {} W of {}, sides {:?} of {sides:?}", r.wall.power, q * area, r.wall.temperature);
        assert!((r.wall.power / (q * area) - 1.0).abs() < 1e-8, "{conductance} {plate:?}: {} of {}", r.wall.power, q * area);
        for (got, exact) in r.wall.temperature.iter().zip(sides) {
            assert!((got - exact).abs() < 1e-6, "{conductance} {plate:?}: {got} of {exact}");
        }
        assert_eq!(r.open_share, 1.0);
    }
}

#[test]
fn two_fluids_and_the_wall_conduct_in_series() {
    conducts_in_series(&[(3.0, None)]);
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn walls_and_plates_of_every_resistance_conduct_in_series() {
    conducts_in_series(&[(0.05, None), (1e9, None), (2.0, Some(1)), (2.0, Some(0))]);
}

/// In insulated boxes, from different temperatures and with the fluids moving, the heat of the two fluids together stays
/// what it was, and what one loses each step is the wall's power over the step, for walls that conduct badly and perfectly.
#[test]
fn heat_crosses_the_wall_without_loss() {
    let h = 0.125;
    for conductance in [0.05, 1e12] {
        let mut domains = [column([0.0, 1.0], h), column([1.0, 2.0], h)];
        domains[0].faces.y_min = FaceCondition::MovingWall { velocity: [0.02, 0.0, 0.0] };
        heat(&mut domains[0]).initial_temperature = kelvin(80.0);
        let m = pair(LIGHT, HEAVY, domains, &step(100.0, 0.5, None));
        let setups = ["Low", "High"].map(|s| Setup::new(&m, Some(s), &[], &Limits::default()).unwrap());
        let mut flows = [0, 1].map(|i: usize| Flow::new(&setups[i], &[]).unwrap());
        let mut shared = SharedWall::new([&setups[0], &setups[1]], [&flows[0], &flows[1]], wall(conductance)).unwrap();
        // ρ c V T above 0 °C, in joules
        let joules = |flows: &[Flow; 2]| {
            [0, 1].map(|i: usize| {
                let scale = setups[i].thermal.as_ref().unwrap().heat_scale * setups[i].time_step;
                (0..flows[i].grid().len()).map(|c| flows[i].temperature(c).unwrap()).sum::<f64>() * scale
            })
        };
        let start = joules(&flows);
        let mut last = start;
        for _ in 0..setups[0].steps {
            let [a, b] = &mut flows;
            shared.step(a, b).unwrap();
            let now = joules(&flows);
            let passed = shared.state().power * setups[0].time_step;
            assert!((last[0] - now[0] - passed).abs() < 1e-10 * start[0], "{conductance}: {last:?} {now:?} {passed}");
            assert!((now[1] - last[1] - passed).abs() < 1e-10 * start[0], "{conductance}: {last:?} {now:?} {passed}");
            last = now;
        }
        assert!((last[0] + last[1] - start[0] - start[1]).abs() < 1e-10 * start[0], "{start:?} {last:?}");
        assert!(last[1] > 0.0 && last[0] < start[0]);
    }
}

/// A counterflow exchanger of two plane passages of height 1 and length `length` along x, of equal capacity rates; the
/// share of the ideal power it passes, and the wall's open share.
fn counterflow(length: f64, conductance: f64, end_time: f64) -> (f64, f64) {
    let (h, u) = (0.125, 0.1);
    let (a, b) = ([1.0, 5e-3, 1000.0, 10.0], [50.0, 4e-3, 20.0, 25.0]);
    let passage = |y: f64, u: f64| {
        let mut d = column([y, y + 1.0], h);
        d.max[0] = length;
        d.max[2] = h;
        let inlet = FaceCondition::Velocity { velocity: [1.5 * u, 0.0, 0.0], profile: Profile::Parabolic };
        let outlet = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
        let t = if u > 0.0 { 0.0 } else { 40.0 };
        heat(&mut d).initial_temperature = kelvin(t);
        if u > 0.0 {
            (d.faces.x_min, d.faces.x_max) = (inlet, outlet);
            heat(&mut d).faces.x_min = held(t);
        } else {
            (d.faces.x_min, d.faces.x_max) = (outlet, inlet);
            heat(&mut d).faces.x_max = held(t);
        }
        d
    };
    let m = pair(a, b, [passage(0.0, u), passage(1.0, -u)], &step(end_time, 0.02, None));
    let r = solve_shared(&m, ["Low", "High"], [&[], &[]], wall(conductance), &Limits::default()).unwrap();
    // The two sides' heat histories hold the same power, one out and one in.
    let [low, high] = [(0, "y_max"), (1, "y_min")].map(|(i, face): (usize, &str)| {
        let side = r.flows[i].heat.iter().find(|h| h.name == face && h.body.is_none()).unwrap();
        *side.power.last().unwrap()
    });
    assert!((low + high).abs() < 1e-9 * low.abs(), "{low} {high}");
    let ideal = a[0] * a[2] * u * h * 40.0;
    (-r.wall.power / ideal, r.open_share)
}

/// Where the wall resists more than the fluids, the exchanger follows effectiveness–NTU for equal capacity rates,
/// ε = N / (1 + N), N = U A / C (W. M. Kays, A. L. London, *Compact Heat Exchangers*, 3rd ed., McGraw-Hill, 1984, ch. 2),
/// with 1/U = 1/G + Σ D_h / (Nu k), D_h twice the height and Nu = 140/26, developed laminar flow between plates with uniform
/// flux on one and the other insulated (R. K. Shah, A. L. London, *Laminar Flow Forced Convection in Ducts*, Academic Press,
/// 1978, ch. VI), over the area the inlet and outlet cells leave open. The entrance's better transfer adds a little.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn a_counterflow_exchanger_follows_effectiveness_ntu() {
    let conductance = 2.0;
    let (got, open) = counterflow(4.0, conductance, 200.0);
    let nusselt = 140.0 / 26.0;
    let u = 1.0 / (1.0 / conductance + 2.0 / (10.0 * nusselt) + 2.0 / (25.0 * nusselt));
    let ntu = u * 4.0 * open / 100.0;
    let exact = ntu / (1.0 + ntu);
    println!("effectiveness {got} of {exact}, {open} of the wall open");
    assert!((got / exact - 1.0).abs() < 0.03, "{got} {exact}");
}

/// The share of the ideal power that [`counterflow`]'s exchanger of length 10 passes with no resistance in the wall, by
/// finite volumes of side 1/`n`: ρ c u(y) ∂T/∂x = k ∇²T in each passage, u the parabola's exact mean over a row, central
/// differences, the inlets held, no conduction out of the outlets, the two half cells at the wall in series. The equations
/// column by column are a band of half width 2`n`, solved directly.
fn finite_volume_counterflow(n: usize) -> f64 {
    let (columns, m) = (10 * n, 2 * n);
    let y = |j: usize| j as f64 / n as f64;
    // ρ c u H and k of each passage, the first flowing along x and the second against it.
    let (capacity, k, inlet) = ([100.0, -100.0], [10.0, 25.0], [0.0, 40.0]);
    // The flow under y, a share of the whole: ∫ 6 y (1 − y) dy.
    let under = |y: f64| 3.0 * y * y - 2.0 * y * y * y;
    let across = 2.0 / (1.0 / k[0] + 1.0 / k[1]);
    let (size, width) = (columns * m, 2 * m + 1);
    let (mut band, mut right) = (vec![0.0; size * width], vec![0.0; size]);
    for i in 0..columns {
        for j in 0..m {
            let (c, s) = (i * m + j, j / n);
            let row = &mut band[c * width..(c + 1) * width];
            let through = capacity[s] * (under(y(j - n * s + 1)) - under(y(j - n * s)));
            for (leaving, end, next) in [(-through, i == 0, 0), (through, i + 1 == columns, 2 * m)] {
                if !end {
                    row[m] += k[s] + leaving / 2.0;
                    row[next] += leaving / 2.0 - k[s];
                } else if leaving > 0.0 {
                    row[m] += leaving;
                } else {
                    row[m] += 2.0 * k[s];
                    right[c] += (2.0 * k[s] - leaving) * inlet[s];
                }
            }
            for (inside, wall, next) in [(j > 0, j == n, m.wrapping_sub(1)), (j + 1 < m, j + 1 == n, m + 1)] {
                if inside {
                    let g = if wall { across } else { k[s] };
                    row[m] += g;
                    row[next] -= g;
                }
            }
        }
    }
    // The cells' Péclet numbers are under 2 for n of 8 and more, so the matrix is diagonally dominant: no pivoting.
    for c in 0..size {
        let (above, below) = band.split_at_mut((c + 1) * width);
        let pivot = &above[c * width..];
        for e in 1..=m.min(size - 1 - c) {
            let row = &mut below[(e - 1) * width..e * width];
            let factor = row[m - e] / pivot[m];
            for u in 1..=m {
                row[m - e + u] -= factor * pivot[m + u];
            }
            right[c + e] -= factor * right[c];
        }
    }
    for c in (0..size).rev() {
        let known: f64 = (1..=m.min(size - 1 - c)).map(|u| band[c * width + m + u] * right[c + u]).sum();
        right[c] = (right[c] - known) / band[c * width + m];
    }
    let power: f64 = (0..columns).map(|i| across * (right[i * m + n] - right[i * m + n - 1])).sum();
    power / (100.0 * 40.0)
}

/// The same exchanger, longer and with a wall that hardly resists: the entrances and the conduction along the fluids count,
/// so the reference is a finite-volume solution of the two steady energy equations ([`finite_volume_counterflow`]). Where
/// an inlet's held temperature meets the wall the flux is singular, so it converges slowly, at an order of about 0.6:
/// the reference is its limit from 8, 16 and 32 cells across (L. F. Richardson, J. A. Gaunt, Phil. Trans. R. Soc. A 226:299–361,
/// 1927, with the order the three show). The lattice, 8 cells across, meets the same corners and also insulates the wall beside
/// the inlet's and outlet's cells: it may miss the limit by twice what the volumes of its own spacing do.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn a_counterflow_exchanger_with_a_perfect_wall() {
    let [coarse, middle, fine] = [8, 16, 32].map(finite_volume_counterflow);
    let ratio = (middle - coarse) / (fine - middle);
    assert!(ratio > 1.0, "{coarse} {middle} {fine} do not converge");
    let limit = fine + (fine - middle) / (ratio - 1.0);
    // The next extrapolation, from 16, 32 and 64 cells, moves by 6e-4 of it.
    assert!((limit - 0.6965).abs() < 1e-4, "{limit}");
    let bound = 2.0 * (limit - coarse) / limit;
    let (got, _) = counterflow(10.0, 1e9, 800.0);
    println!("effectiveness {got} of {limit}, bound {bound}");
    assert!((got / limit - 1.0).abs() < bound, "{got} {limit} {bound}");
}

/// Steps of 0.6 s and 0.2 s to 0.25 s: the longer alone would not take one step; together they take the shorter.
#[test]
fn the_common_time_step_is_chosen_before_either_flow_is_checked() {
    let h = 0.125;
    let mut m = pair(LIGHT, HEAVY, [column([0.0, 1.0], h), column([1.0, 2.0], h)], &step(0.25, 0.6, None));
    assert!(solve_shared(&m, ["Low", "High"], [&[], &[]], wall(1.0), &Limits::default()).is_err());
    let mut s = m.step("High").unwrap().clone();
    if let Procedure::Fluid { time_step, .. } = &mut s.procedure {
        *time_step = Some(0.2);
    }
    m.replace_step(s).unwrap();
    let r = solve_shared(&m, ["Low", "High"], [&[], &[]], wall(1.0), &Limits::default()).unwrap();
    assert_eq!([0, 1].map(|i: usize| (r.flows[i].stats.steps, r.flows[i].stats.time_step)), [(1, 0.2); 2]);
    assert!(r.flows[0].warnings.iter().any(|w| w.contains("needs the shorter one")), "{:?}", r.flows[0].warnings);
}

/// A flow without a time step of its own whose automatic one its acceleration refuses runs at its neighbour's shorter one.
#[test]
fn an_automatic_time_step_is_checked_as_the_common_one() {
    let h = 0.125;
    let mut low = column([0.0, 1.0], h);
    // The automatic step is long where the flow is slow: a/h dt² is 0.016 there, and 0.0006 at 0.5 s.
    low.acceleration = [3.072e-4, 0.0, 0.0];
    let mut m = pair(LIGHT, HEAVY, [low, column([1.0, 2.0], h)], &step(1.0, 0.5, None));
    let mut s = m.step("Low").unwrap().clone();
    if let Procedure::Fluid { time_step, end_time, steps, .. } = &mut s.procedure {
        (*time_step, *end_time, *steps) = (None, Some(1000.0), None);
    }
    m.replace_step(s.clone()).unwrap();
    let e = Setup::new(&m, Some("Low"), &[], &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("lattice acceleration"), "{e}");
    s = m.step("High").unwrap().clone();
    if let Procedure::Fluid { end_time, .. } = &mut s.procedure {
        *end_time = Some(1000.0);
    }
    m.replace_step(s).unwrap();
    let [low, high] = prepare(&m, ["Low", "High"], [&[], &[]], &Limits::default()).unwrap();
    assert_eq!([low.time_step, high.time_step], [0.5; 2]);
}

/// The frames of both flows count together, for prepared flows too.
#[test]
fn the_frames_of_both_flows_count_together() {
    let h = 0.125;
    let m = pair(LIGHT, HEAVY, [column([0.0, 1.0], h), column([1.0, 2.0], h)], &step(1.0, 0.5, None));
    let setups = ["Low", "High"].map(|s| Setup::new(&m, Some(s), &[], &Limits::default()).unwrap());
    let one = fieldcraft_lbm::memory::Memory::of(&setups[0], fieldcraft_lbm::Choice::Cpu).unwrap().frame_bytes;
    let mut flows = [0, 1].map(|i: usize| Flow::new(&setups[i], &[]).unwrap());
    let mut shared = SharedWall::new([&setups[0], &setups[1]], [&flows[0], &flows[1]], wall(1.0)).unwrap();
    let limits = Limits { max_frame_bytes: one + one / 2, ..Limits::default() };
    let [a, b] = &mut flows;
    let e = run_shared([&setups[0], &setups[1]], [a, b], &mut shared, &limits).unwrap_err().to_string();
    assert!(e.contains("together"), "{e}");
}

/// A flow of another setup, and a stop rule on one side only, are refused by the calls that take prepared flows.
#[test]
fn flows_and_rules_that_do_not_match_are_refused() {
    let h = 0.125;
    let m = pair(LIGHT, HEAVY, [column([0.0, 1.0], h), column([1.0, 2.5], h)], &step(1.0, 0.5, None));
    let mut setups = ["Low", "High"].map(|s| Setup::new(&m, Some(s), &[], &Limits::default()).unwrap());
    let mut flows = [0, 1].map(|i: usize| Flow::new(&setups[i], &[]).unwrap());
    let e = SharedWall::new([&setups[0], &setups[1]], [&flows[1], &flows[0]], wall(1.0)).unwrap_err().to_string();
    assert!(e.contains("not built from its setup"), "{e}");
    // On the same cells, but of another fluid: the heat its lattice's numbers stand for is another.
    let mut other = m.clone();
    other.replace_material("A", fluid([1.25, 1e-3, 50.0, 0.05])).unwrap();
    let denser = Flow::new(&Setup::new(&other, Some("Low"), &[], &Limits::default()).unwrap(), &[]).unwrap();
    let e = SharedWall::new([&setups[0], &setups[1]], [&denser, &flows[1]], wall(1.0)).unwrap_err().to_string();
    assert!(e.contains("not built from its setup"), "{e}");
    // Of another conductivity alone: its temperature lattice relaxes at another rate.
    let mut other = m.clone();
    other.replace_material("A", fluid([LIGHT[0], LIGHT[1], LIGHT[2], 2.0 * LIGHT[3]])).unwrap();
    let conducts = Flow::new(&Setup::new(&other, Some("Low"), &[], &Limits::default()).unwrap(), &[]).unwrap();
    let e = SharedWall::new([&setups[0], &setups[1]], [&conducts, &flows[1]], wall(1.0)).unwrap_err().to_string();
    assert!(e.contains("not built from its setup"), "{e}");
    let mut shared = SharedWall::new([&setups[0], &setups[1]], [&flows[0], &flows[1]], wall(1.0)).unwrap();
    // The wall of these flows does not serve a pair with another time step, whose lattice heat is another.
    let slower = pair(LIGHT, HEAVY, [column([0.0, 1.0], h), column([1.0, 2.5], h)], &step(1.0, 0.25, None));
    let others = ["Low", "High"].map(|s| Setup::new(&slower, Some(s), &[], &Limits::default()).unwrap());
    let [mut a, mut b] = [0, 1].map(|i: usize| Flow::new(&others[i], &[]).unwrap());
    let e = run_shared([&others[0], &others[1]], [&mut a, &mut b], &mut shared, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("not made for the flows"), "{e}");
    let mut ruled = m.clone();
    let mut s = ruled.step("Low").unwrap().clone();
    if let Procedure::Fluid { steady, .. } = &mut s.procedure {
        *steady = Some(Steady { monitors: vec![], tolerance: 1e-3, window: Some(0.5), min_time: None, divergence: None, averaging: None });
    }
    ruled.replace_step(s).unwrap();
    setups[0] = Setup::new(&ruled, Some("Low"), &[], &Limits::default()).unwrap();
    let [a, b] = &mut flows;
    let e = run_shared([&setups[0], &setups[1]], [a, b], &mut shared, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("or neither"), "{e}");
}

/// With stop rules on both the run ends when both flows are steady, both at the same step; when the time runs out first,
/// neither is called steady.
#[test]
fn the_run_ends_when_both_flows_are_steady() {
    let h = 0.125;
    for (tolerance, end_time, steady) in [(1e-3, 8000.0, true), (1e-6, 1000.0, false)] {
        let mut domains = [column([0.0, 1.0], h), column([1.0, 2.0], h)];
        domains[0].faces.y_min = FaceCondition::MovingWall { velocity: [0.02, 0.0, 0.0] };
        domains[1].faces.y_max = FaceCondition::MovingWall { velocity: [0.01, 0.0, 0.0] };
        heat(&mut domains[0]).faces.y_min = held(100.0);
        heat(&mut domains[1]).faces.y_max = held(0.0);
        let mut p = step(end_time, 0.5, None);
        if let Procedure::Fluid { steady: rule, .. } = &mut p {
            *rule = Some(Steady { monitors: vec![], tolerance, window: Some(200.0), min_time: None, divergence: None, averaging: None });
        }
        let m = pair(LIGHT, HEAVY, domains, &p);
        let r = solve_shared(&m, ["Low", "High"], [&[], &[]], wall(3.0), &Limits::default()).unwrap();
        let reasons = [0, 1].map(|i: usize| r.flows[i].steady.as_ref().unwrap().reason == fieldcraft_lbm::StopReason::Steady);
        assert_eq!(reasons, [steady; 2], "{tolerance}");
        assert_eq!(r.flows[0].stats.steps, r.flows[1].stats.steps);
        assert_eq!((r.flows[0].stats.steps as f64) * 0.5 < end_time, steady, "{}", r.flows[0].stats.steps);
    }
}

/// Domains that do not touch cell for cell, faces that are not free walls and steps of different lengths are refused.
#[test]
fn what_cannot_share_a_wall_is_refused() {
    let h = 0.125;
    let sound = || [column([0.0, 1.0], h), column([1.0, 2.0], h)];
    let refused = |domains: [FluidDomain; 2], edit: &dyn Fn(&mut Model), wall: SharedWallSetup, says: &str| {
        let mut m = pair(LIGHT, HEAVY, domains, &step(10.0, 0.5, None));
        edit(&mut m);
        let e = solve_shared(&m, ["Low", "High"], [&[], &[]], wall, &Limits::default()).unwrap_err().to_string();
        assert!(e.contains(says), "{says}: {e}");
    };
    let none = |_: &mut Model| {};
    let mut apart = sound();
    apart[1] = column([1.125, 2.125], h);
    refused(apart, &none, wall(1.0), "is not where");
    let mut wide = sound();
    wide[1].max[0] = 0.5;
    refused(wide, &none, wall(1.0), "same range along x");
    let mut coarse = sound();
    coarse[1] = column([1.0, 2.0], 0.25);
    refused(coarse, &none, wall(1.0), "spacings differ");
    let mut heated = sound();
    heat(&mut heated[1]).faces.y_min = held(5.0);
    refused(heated, &none, wall(1.0), "no other thermal condition");
    let mut cold = sound();
    cold[0].thermal = None;
    refused(cold, &none, wall(1.0), "on both sides");
    refused(sound(), &none, SharedWallSetup { face: BoxFace::XMax, conductance: 1.0 }, "must be a wall");
    for conductance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        refused(sound(), &none, wall(conductance), "not a positive number");
    }
    let longer = |m: &mut Model| {
        let mut s = m.step("High").unwrap().clone();
        if let Procedure::Fluid { end_time, .. } = &mut s.procedure {
            *end_time = Some(20.0);
        }
        m.replace_step(s).unwrap();
    };
    refused(sound(), &longer, wall(1.0), "same end time");
}
