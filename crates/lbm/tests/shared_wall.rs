//! Two fluids side by side with a wall between them (`shared.rs`), against closed forms: our own analytic models, no external
//! decks.
mod common;

use common::*;
use fieldcraft_lbm::{Flow, Limits, Obstacle, Setup, SharedWall, SharedWallSetup, solve_shared};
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
#[test]
fn two_fluids_and_the_wall_conduct_in_series() {
    let h = 0.125;
    let area = (2.0 * h) * (2.0 * h);
    for (conductance, plate) in [(0.05, None), (3.0, None), (1e9, None), (2.0, Some(1)), (2.0, Some(0))] {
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

/// The same exchanger, longer and with a wall that hardly resists: the entrances and the conduction along the fluids count, so
/// the reference is our own finite-volume solution of the two steady energy equations with the parabolic velocities (central
/// differences, 32 cells across each passage): 0.69155.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn a_counterflow_exchanger_with_a_perfect_wall() {
    let (got, _) = counterflow(10.0, 1e9, 800.0);
    println!("effectiveness {got} of 0.69155");
    assert!((got / 0.69155 - 1.0).abs() < 0.015, "{got}");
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
