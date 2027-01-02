//! `solve_gas_flow` against the closed forms of gas dynamics: an oblique shock, a Prandtl–Meyer corner, the
//! flow past a cone (Taylor–Maccoll) and the de Laval nozzle, started, with a shock and wholly subsonic.

use fieldcraft_parallel::with_threads;
use fieldcraft_solver::Error;
use fieldcraft_solver::gas_flow::{GasFlowInput, GasFlowResult, GasInlet, THRESHOLD, solve_gas_flow};

const G: f64 = 1.4;
const R: f64 = 287.0;
const PRESSURE: f64 = 1.0e5;
const TEMPERATURE: f64 = 300.0;

fn channel(lower: &[[f64; 2]], upper: &[[f64; 2]], axial: bool, inlet: GasInlet, cells: [usize; 2]) -> GasFlowInput {
    GasFlowInput {
        lower: lower.to_vec(),
        upper: upper.to_vec(),
        axial,
        depth: 1.0,
        heat_ratio: G,
        gas_constant: R,
        inlet,
        outlet_pressure: None,
        cells,
        threshold: THRESHOLD,
        max_steps: 6000,
        tolerance: 1e-4,
    }
}

fn stream(mach: f64) -> GasInlet {
    GasInlet::Stream { mach, pressure: PRESSURE, temperature: TEMPERATURE }
}

fn solve(input: &GasFlowInput) -> GasFlowResult {
    let r = solve_gas_flow(input).unwrap();
    assert!(r.converged && r.warnings.is_empty(), "{} {:?}", r.residual, r.warnings);
    r
}

/// The root of a function that rises through 0 between `a` and `b`.
fn root(mut a: f64, mut b: f64, f: impl Fn(f64) -> f64) -> f64 {
    for _ in 0..100 {
        let m = 0.5 * (a + b);
        if f(m) < 0.0 { a = m } else { b = m }
    }
    0.5 * (a + b)
}

/// p/p₀ of a flow without loss.
fn expanded(m: f64) -> f64 {
    (1.0 + 0.2 * m * m).powf(-3.5)
}

/// The pressure ratio of a shock whose normal Mach number is `m`.
fn shock(m: f64) -> f64 {
    1.0 + 2.0 * G / (G + 1.0) * (m * m - 1.0)
}

/// The angle by which a shock at `beta` turns a stream of Mach number `m`.
fn turned(m: f64, beta: f64) -> f64 {
    (2.0 / beta.tan() * ((m * beta.sin()).powi(2) - 1.0) / (m * m * (G + (2.0 * beta).cos()) + 2.0)).atan()
}

/// A stream in a straight channel or pipe stays as it is, faster and slower than sound.
#[test]
fn a_uniform_stream_stays() {
    for (axial, mach, out) in [(false, 2.0, None), (true, 2.0, None), (true, 0.5, Some(PRESSURE))] {
        let mut input = channel(&[[0.0, 0.1], [2.0, 0.1]], &[[0.0, 1.0], [0.7, 1.0], [2.0, 1.0]], axial, stream(mach), [12, 5]);
        input.outlet_pressure = out;
        let r = solve(&input);
        assert_eq!((r.cells, r.steps), ([12, 5], 1));
        for c in &r.field {
            assert!(
                (c.pressure / PRESSURE - 1.0).abs() < 1e-11 && (c.mach - mach).abs() < 1e-11 && (c.temperature - TEMPERATURE).abs() < 1e-8,
                "{c:?}"
            );
        }
        let area = if axial { std::f64::consts::PI * 0.99 } else { 0.9 };
        let c = (G * R * TEMPERATURE).sqrt();
        let flow = PRESSURE / (R * TEMPERATURE) * mach * c * area;
        assert!((r.outlet.mass_flow / flow - 1.0).abs() < 1e-10 && (r.inlet.area / area - 1.0).abs() < 1e-12, "{:?}", r.outlet);
        assert!((r.outlet.impulse / (PRESSURE * area * (1.0 + G * mach * mach)) - 1.0).abs() < 1e-10);
        assert!(r.forces[0][0].abs() < 1e-6 && (axial || (r.forces[1][1] / (2.0 * PRESSURE) - 1.0).abs() < 1e-10), "{:?}", r.forces);
    }
}

/// A 10° ramp in a stream at Mach 2: behind the shock at 39.3° the pressure is 1.7066 times the stream's. A corner that
/// falls away by 10° expands it round a Prandtl–Meyer fan to Mach 2.385, 0.548 times.
#[test]
fn a_ramp_and_a_corner_turn_a_supersonic_stream() {
    let angle = 10f64.to_radians();
    let beta = root(0.5f64.asin() + 1e-9, 1.0, |b| turned(2.0, b) - angle);
    let compressed = shock(2.0 * beta.sin());
    let nu = |m: f64| 6f64.sqrt() * ((m * m - 1.0) / 6.0).sqrt().atan() - (m * m - 1.0).sqrt().atan();
    let after = root(2.0, 4.0, |m| nu(m) - nu(2.0) - angle);
    let thinned = expanded(after) / expanded(2.0);
    assert!((compressed - 1.7066).abs() < 1e-3 && (thinned - 0.5480).abs() < 1e-3, "{compressed} {thinned}");
    for (rise, exact) in [(angle.tan(), compressed), (-angle.tan(), thinned)] {
        let r = solve(&channel(&[[0.0, 0.0], [0.5, 0.0], [1.5, rise]], &[[0.0, 1.0], [1.5, 1.0]], false, stream(2.0), [30, 20]));
        assert_eq!(r.cells, [30, 20]);
        // From a third of the ramp on; before the waves come back from the upper wall.
        for p in r.lower.iter().filter(|p| p.at[0] > 0.9) {
            assert!((p.pressure / PRESSURE / exact - 1.0).abs() < 0.01, "{p:?} vs {exact}");
        }
        // The steady momentum balance.
        let lost = r.inlet.impulse - r.outlet.impulse;
        assert!((r.forces[0][0] + r.forces[1][0] - lost).abs() < 1e-3 * r.inlet.impulse && r.forces[0][0] * rise > 0.0, "{:?} vs {lost}", r.forces);
        assert!((r.inlet.mass_flow / r.outlet.mass_flow - 1.0).abs() < 1e-3);
    }
}

/// The surface of a cone in a stream at Mach `m` whose shock is at `beta`: its half angle and pressure over the
/// stream's, by the equation of Taylor and Maccoll (Proc. R. Soc. Lond. A 139:278–311, 1933) from the shock inwards.
fn cone(m: f64, beta: f64) -> (f64, f64) {
    let normal = m * beta.sin();
    let behind = ((1.0 + 0.2 * normal * normal) / (G * normal * normal - 0.2)).sqrt() / (beta - turned(m, beta)).sin();
    // Velocities over the greatest one, along the ray and across it.
    let v = (1.0 + 5.0 / (behind * behind)).sqrt().recip();
    let start = beta - turned(m, beta);
    let (mut r, mut t, mut angle, h) = (v * start.cos(), -v * start.sin(), beta, -1e-4);
    let rate = |r: f64, t: f64, angle: f64| {
        let a = 0.2 * (1.0 - r * r - t * t);
        (t, (t * t * r - a * (2.0 * r + t / angle.tan())) / (a - t * t))
    };
    while t < 0.0 && angle > 1e-3 {
        let (a, b) = rate(r, t, angle);
        let (a, b) = rate(r + 0.5 * h * a, t + 0.5 * h * b, angle + 0.5 * h);
        (r, t, angle) = (r + h * a, t + h * b, angle + h);
    }
    let surface = (5.0 / (1.0 / (r * r) - 1.0)).sqrt();
    // Without loss from behind the shock.
    (angle, shock(normal) * expanded(surface) / expanded(behind))
}

/// A cone of 15° at Mach 2: 1.5666 times the stream's pressure on its surface, away from the tip.
#[test]
fn a_cone_has_the_pressure_of_taylor_and_maccoll() {
    let half = 15f64.to_radians();
    let beta = root(0.5f64.asin() + 1e-4, 1.0, |b| cone(2.0, b).0 - half);
    let exact = cone(2.0, beta).1;
    assert!((exact - 1.5666).abs() < 2e-3, "{exact}");
    let r = solve(&channel(&[[0.0, 0.0], [0.4, 0.0], [1.4, half.tan()]], &[[0.0, 1.0], [1.4, 1.0]], true, stream(2.0), [60, 40]));
    for p in r.lower.iter().filter(|p| p.at[0] > 0.9) {
        assert!((p.pressure / PRESSURE / exact - 1.0).abs() < 0.01, "{p:?} vs {exact}");
    }
}

/// A slender nozzle whose area falls from 1.5 to 1 and rises back to 1.5, against the flow in one dimension.
#[test]
fn a_nozzle_chokes_shocks_and_flows_subsonic() {
    let area = |m: f64| ((1.0 + 0.2 * m * m) / 1.2).powi(3) / m;
    let wall = |axial: bool| -> Vec<[f64; 2]> {
        (0..=40)
            .map(|k| {
                let x = 0.25 * f64::from(k);
                let a = 1.25 + 0.25 * (std::f64::consts::TAU * x / 10.0).cos();
                [x, if axial { (a / std::f64::consts::PI).sqrt() } else { a }]
            })
            .collect()
    };
    let choked = PRESSURE / (R * TEMPERATURE).sqrt() * G.sqrt() * (2.0f64 / 2.4).powi(3);
    let supersonic = root(1.0, 5.0, |m| area(m) - 1.5);
    for axial in [false, true] {
        let mut input =
            channel(&[[0.0, 0.0], [10.0, 0.0]], &wall(axial), axial, GasInlet::Reservoir { pressure: PRESSURE, temperature: TEMPERATURE }, [40, 6]);
        let last = |r: &GasFlowResult| *r.stations.last().unwrap();
        // Into a vacuum: sound in the throat, Mach 1.854 at the end.
        let r = solve(&input);
        assert!((r.inlet.mass_flow / choked - 1.0).abs() < 5e-3 && (r.outlet.mass_flow / choked - 1.0).abs() < 5e-3, "{:?}", r.inlet);
        assert!((last(&r).mach / supersonic - 1.0).abs() < 0.03, "{:?} vs {supersonic}", last(&r));
        assert!((last(&r).pressure / PRESSURE / expanded(supersonic) - 1.0).abs() < 0.06, "{:?}", last(&r));
        assert!((last(&r).total_pressure / PRESSURE - 1.0).abs() < 0.01, "{:?}", last(&r));

        // Against 0.75 of the reservoir's pressure a shock stands where the area is 1.232, and costs 11 % of the
        // total pressure.
        let kept = |m: f64| (1.2 * m * m / (1.0 + 0.2 * m * m)).powf(3.5) * (2.4 / (2.8 * m * m - 0.4)).powf(2.5);
        let leaves = |m: f64| kept(m) * expanded(root(0.01, 1.0, |e| 1.5 * kept(m) - area(e)));
        let before = root(1.0, supersonic, |m| 0.75 - leaves(m));
        let place = 10.0 - 10.0 / std::f64::consts::TAU * ((area(before) - 1.25) / 0.25).acos();
        assert!((before - 1.6117).abs() < 1e-3 && (place - 7.562).abs() < 1e-2, "{before} {place}");
        input.outlet_pressure = Some(0.75 * PRESSURE);
        let r = solve(&input);
        assert!((r.outlet.mass_flow / choked - 1.0).abs() < 5e-3, "{:?}", r.outlet);
        assert!((last(&r).total_pressure / PRESSURE - kept(before)).abs() < 0.01, "{:?} vs {}", last(&r), kept(before));
        let peak = r.stations.iter().max_by(|a, b| a.mach.total_cmp(&b.mach)).unwrap();
        assert!((peak.x - place).abs() < 0.4 && (peak.mach - before).abs() < 0.08, "{peak:?} vs {place}, {before}");

        // Against 0.9 it is subsonic all along.
        input.outlet_pressure = Some(0.9 * PRESSURE);
        let end = root(0.0, 1.0, |m| 0.9 - expanded(m));
        let r = solve(&input);
        assert!((r.outlet.mass_flow / choked / (1.5 / area(end)) - 1.0).abs() < 0.02, "{:?}", r.outlet);
        assert!(r.stations.iter().all(|s| s.mach < 0.9));
    }
}

/// A converging passage from a reservoir chokes at its end: below the sonic pressure (0.528 p₀) the outlet's pressure
/// changes nothing, and the flow is at most the one-dimensional A p₀ √(γ/(R T₀)) (2/(γ + 1))³ (γ = 1.4), a few
/// percent less for the gas that comes in at an angle.
#[test]
fn a_converging_passage_is_choked_below_the_sonic_pressure() {
    let reservoir = GasInlet::Reservoir { pressure: 10.0 * PRESSURE, temperature: TEMPERATURE };
    let flow = |outlet: f64| {
        let input = channel(&[[0.0, 0.0], [1.0, 0.0]], &[[0.0, 1.0], [1.0, 0.5]], false, reservoir, [40, 6]);
        solve(&GasFlowInput { outlet_pressure: Some(outlet), ..input }).outlet.mass_flow
    };
    let most = 0.5 * 10.0 * PRESSURE * (G / (R * TEMPERATURE)).sqrt() * (2.0 / (G + 1.0)).powi(3);
    let (two, one) = (flow(2.0 * PRESSURE), flow(PRESSURE));
    assert!((one / two - 1.0).abs() < 1e-2, "{one} at 1 bar, {two} at 2 bar");
    assert!(one > 0.9 * most && one < 1.01 * most, "{one} of {most}");
}

/// The steps of a very flat cell are very short, so little changes in one: that alone is not a steady flow. The outlet is
/// held above the stream's pressure, which has to work its way up the channel.
#[test]
fn a_short_step_is_not_a_steady_flow() {
    let mut input = channel(&[[0.0, 0.0], [1.0, 0.0]], &[[0.0, 1e-14], [1.0, 1e-14]], false, stream(0.5), [8, 4]);
    input.outlet_pressure = Some(1.1e5);
    input.max_steps = 20;
    if let Ok(flow) = solve_gas_flow(&input) {
        assert!(!flow.converged && flow.steps == 20, "{} steps", flow.steps);
    }
}

#[test]
fn threads_do_not_change_the_flow() {
    let mut input = channel(&[[0.0, 0.0], [0.5, 0.0], [1.5, 0.2]], &[[0.0, 1.0], [1.5, 1.0]], false, stream(2.0), [60, 40]);
    input.max_steps = 20;
    let one = with_threads(1, || solve_gas_flow(&input).unwrap());
    assert_eq!(one, with_threads(4, || solve_gas_flow(&input).unwrap()));
    // Twenty steps are too few, and the reply says so.
    assert!(!one.converged && one.steps == 20 && one.warnings[0].contains("did not settle"), "{:?}", one.warnings);
}

/// A host that asks it to stop is heard at the next step, and the solve does not start again with shorter steps.
#[test]
fn a_cancelled_flow_stops() {
    let input = channel(&[[0.0, 0.0], [1.0, 0.0]], &[[0.0, 1.0], [1.0, 1.0]], false, stream(2.0), [8, 4]);
    let progress = fieldcraft_model::progress::Progress::new();
    progress.cancel();
    fieldcraft_model::progress::scoped(Some(progress), || {
        assert!(matches!(solve_gas_flow(&input), Err(Error::Model(fieldcraft_model::Error::Cancelled))));
    });
}

#[test]
fn refused_inputs() {
    let good = channel(&[[0.0, 0.0], [1.0, 0.0]], &[[0.0, 1.0], [1.0, 1.0]], true, stream(2.0), [8, 4]);
    solve(&good);
    let edits: [(&str, fn(&mut GasFlowInput)); 17] = [
        ("2 to 1000 points", |i| i.lower.truncate(1)),
        ("not finite", |i| i.upper[1][1] = f64::NAN),
        ("goes back", |i| i.upper.push([0.5, 1.0])),
        ("the same x", |i| i.upper[1][0] = 2.0),
        ("not above", |i| i.upper[1][1] = 0.0),
        ("round an axis", |i| i.lower[0][1] = -1.0),
        ("depth", |i| i.depth = 0.0),
        ("gas constant", |i| i.gas_constant = f64::INFINITY),
        ("heat ratio", |i| i.heat_ratio = 1.0),
        ("Mach number", |i| i.inlet = stream(0.0)),
        ("temperature", |i| i.inlet = GasInlet::Reservoir { pressure: 1.0, temperature: 0.0 }),
        ("below the reservoir's", |i| {
            i.inlet = GasInlet::Reservoir { pressure: 1.0, temperature: 300.0 };
            i.outlet_pressure = Some(1.0);
        }),
        ("outlet's pressure", |i| i.outlet_pressure = Some(-1.0)),
        ("cells across", |i| i.cells[1] = 1),
        ("the limit is", |i| i.cells = [4000, 1000]),
        ("threshold", |i| i.threshold = f64::NAN),
        ("tolerance", |i| i.tolerance = 0.0),
    ];
    for (say, edit) in edits {
        let mut input = good.clone();
        edit(&mut input);
        let e = solve_gas_flow(&input).unwrap_err().to_string();
        assert!(e.contains(say), "{say}: {e}");
    }
    // A length that overflows, and a crossing between two corners a round-off apart.
    let far = GasFlowInput { lower: vec![[-1e308, 0.0], [1e308, 0.0]], upper: vec![[-1e308, 1.0], [1e308, 1.0]], ..good.clone() };
    assert!(solve_gas_flow(&far).unwrap_err().to_string().contains("no usable length"));
    let spike = vec![[0.0, 1.0], [0.5, 1.0], [0.500_000_000_1, -1.0], [0.500_000_000_2, 1.0], [1.0, 1.0]];
    let crossed = GasFlowInput { upper: spike, ..good.clone() };
    assert!(solve_gas_flow(&crossed).unwrap_err().to_string().contains("not above"));
    let mut long = good.clone();
    (long.cells, long.max_steps) = ([1000, 100], 1_000_000);
    assert!(solve_gas_flow(&long).unwrap_err().to_string().contains("together the limit"));
    // Out of range, not a crash.
    for (pressure, temperature) in [(1e-300, 1e300), (1e300, 1e-300), (1e300, 1e300)] {
        let _ = solve_gas_flow(&GasFlowInput { inlet: GasInlet::Stream { mach: 30.0, pressure, temperature }, ..good.clone() });
    }
}
