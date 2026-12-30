//! Liquid followed as particles ([`fieldcraft_solver::splash`]) against closed forms and an experiment.
//!
//! - **A drop that stretches** (Monaghan 1994, §5): an ellipse with u = (−A x, A y), and nothing around it,
//!   stays one, a′ = −A a, b′ = A b, with A′ = A² (a² − b²)/(a² + b²).
//! - **Standing and driven waves** of small height in a tank: ω² = g k tanh(k H); a tank of width L that
//!   moves with the acceleration a(t) drives the surface's shares cos(nπx/L), n odd, by
//!   β″ + ωₙ²β = 4 tanh(kₙH) a/(kₙL) (O. M. Faltinsen, *A numerical nonlinear method of sloshing in tanks with
//!   two-dimensional flow*, J. Ship Res. 22:193–202, 1978, for the linear solution).
//! - **A column that strikes the floor**: the pressure of the water hammer, ρcu, until the sound has been to
//!   the top and back.
//! - **A viscous column falling between walls**: the start of plane Poiseuille flow driven by gravity.
//! - **A breaking dam**: J. C. Martin, W. J. Moyce, Phil. Trans. R. Soc. A 244:312–324, 1952, Tables 2 and 6.

use fieldcraft_solver::Error;
use fieldcraft_solver::splash::{LiquidBlock, MAX_ROWS, Shake, SplashInput, SplashResult, solve_splash};

const PI: f64 = std::f64::consts::PI;
const WATER: f64 = 1000.0;

fn block(low: [f64; 2], high: [f64; 2]) -> LiquidBlock {
    LiquidBlock { low, high, round: false, velocity: [0.0; 2], stretch: 0.0 }
}

fn tank(size: [f64; 2], liquid: LiquidBlock, spacing: f64, time: f64) -> SplashInput {
    SplashInput {
        tank: size,
        lid: false,
        liquid: vec![liquid],
        boxes: Vec::new(),
        density: WATER,
        viscosity: 0.0,
        no_slip: false,
        gravity: 10.0,
        shake: None,
        sound_speed: None,
        spacing,
        time,
        gauges: Vec::new(),
        rows: 100,
        pictures: 0,
    }
}

fn solve(input: &SplashInput) -> SplashResult {
    solve_splash(input).unwrap()
}

#[test]
fn a_still_tank_has_the_weight_of_its_water_on_its_walls() {
    let mut input = tank([1.0, 1.2], block([0.0; 2], [1.0; 2]), 0.05, 1.0);
    input.gauges = vec![[0.5, 0.0], [0.5, 0.5], [0.5, 1.15]];
    let r = solve(&input);
    let last = r.rows.last().unwrap();
    assert_eq!((r.rows.len(), r.particles, r.spilled), (101, 400, 0.0));
    assert!((last.time - 1.0).abs() < 1e-12 && r.rows[0].time == 0.0);
    // ρgH²/2 on each side, ρg(H − y) at the gauges.
    for (side, sign) in [(0, -1.0), (1, 1.0)] {
        assert!((sign * last.forces[side][0] / 5000.0 - 1.0).abs() < 0.04, "{:?}", last.forces);
    }
    let down: f64 = last.forces.iter().map(|f| f[1]).sum();
    assert!((down / -1e4 - 1.0).abs() < 0.03, "{down}");
    assert!((last.pressures[0] / 1e4 - 1.0).abs() < 0.03 && (last.pressures[1] / 5e3 - 1.0).abs() < 0.05, "{:?}", last.pressures);
    assert!(last.speed < 0.02 && r.compression < 0.012, "{} {}", last.speed, r.compression);
}

#[test]
fn a_stretching_drop_follows_its_ellipse() {
    let errors: Vec<f64> = [0.1, 0.05]
        .iter()
        .map(|spacing| {
            let drop = LiquidBlock { round: true, stretch: 1.0, ..block([2.0; 2], [4.0; 2]) };
            let mut input = tank([6.0; 2], drop, *spacing, 1.0);
            (input.gravity, input.sound_speed, input.pictures) = (0.0, Some(20.0), 1);
            let r = solve(&input);
            let (mut a, mut b, mut s) = (1.0_f64, 1.0_f64, 1.0_f64);
            let n = 10_000;
            let dt = 1.0 / f64::from(n);
            for _ in 0..n {
                let rate = |a: f64, b: f64, s: f64| s * s * (a * a - b * b) / (a * a + b * b);
                let half = s + 0.5 * dt * rate(a, b, s);
                let (am, bm) = (a - 0.5 * dt * s * a, b + 0.5 * dt * s * b);
                (a, b, s) = (a - dt * half * am, b + dt * half * bm, s + dt * rate(am, bm, half));
            }
            // An ellipse's semi-axis is twice the spread of its area along it.
            let (_, drops) = &r.pictures[0];
            let spread = |k: usize| 2.0 * (drops.iter().map(|d| (d.position[k] - 3.0).powi(2)).sum::<f64>() / drops.len() as f64).sqrt();
            assert!((spread(0) / a - 1.0).abs() < 0.05, "{} vs {a}", spread(0));
            // Nothing outside pushes it.
            let last = r.rows.last().unwrap();
            assert!((last.centre[0] - 3.0).abs() < 1e-9 && (last.centre[1] - 3.0).abs() < 1e-9, "{:?}", last.centre);
            (spread(1) / b - 1.0).abs()
        })
        .collect();
    assert!(errors[0] < 0.03 && errors[1] < 0.012, "{errors:?}");
}

/// A tank twice as wide as its water is deep, shaken from rest at 0.6 of its first natural frequency.
#[test]
fn a_shaken_tank_sloshes_as_linear_theory_says() {
    let (length, depth, spacing) = (1.0, 0.5, 0.025);
    let mode = |n: f64| (10.0 * n * PI / length * (n * PI * depth / length).tanh()).sqrt();
    let mut input = tank([length, 1.0], block([0.0; 2], [length, depth]), spacing, 1.5);
    let shake = Shake { amplitude: 0.004, frequency: 0.6 * mode(1.0) / (2.0 * PI) };
    (input.shake, input.rows) = (Some(shake), 150);
    let r = solve(&input);
    let drive = 2.0 * PI * shake.frequency;
    // The centre of mass: −Σ 2β/(k²HL).
    let exact = |t: f64| -> f64 {
        [1.0, 3.0, 5.0]
            .iter()
            .map(|n| {
                let k = n * PI / length;
                let force = shake.amplitude * drive * drive * 4.0 * (k * depth).tanh() / (k * length);
                let height = force / (mode(*n).powi(2) - drive * drive) * ((drive * t).cos() - (mode(*n) * t).cos());
                -2.0 * height / (k * k * depth * length)
            })
            .sum()
    };
    let most = r.rows.iter().map(|w| exact(w.time).abs()).fold(0.0, f64::max);
    let error = r.rows.iter().map(|w| (w.centre[0] - 0.5 * length - exact(w.time)).abs()).fold(0.0, f64::max);
    assert!(error < 0.1 * most, "{error} of {most}");
}

#[test]
fn a_column_that_strikes_the_floor_has_the_pressure_of_the_water_hammer() {
    let (c, speed, width) = (20.0, 0.2, 0.5);
    let column = LiquidBlock { velocity: [0.0, -speed], ..block([0.0; 2], [width, 1.0]) };
    let mut input = tank([width, 1.2], column, 0.05, 0.13);
    (input.gravity, input.sound_speed, input.rows) = (0.0, Some(c), 260);
    let r = solve(&input);
    let push = |row: &fieldcraft_solver::splash::SplashRow| -row.forces[2][1];
    // ρcu over the width, until 2H/c = 0.1 s.
    let steady: Vec<f64> = r.rows.iter().filter(|w| (0.03..0.07).contains(&w.time)).map(push).collect();
    let mean = steady.iter().sum::<f64>() / steady.len() as f64;
    assert!((mean / (WATER * c * speed * width) - 1.0).abs() < 0.07, "{mean}");
    let last = r.rows.last().unwrap();
    // Then it leaves upwards, and the floor lets go of it.
    assert!(push(last).abs() < 1e-6 && r.rows.iter().all(|w| push(w) >= -1e-9));
    let impulse: f64 = r.rows.windows(2).map(|w| 0.5 * (push(&w[0]) + push(&w[1])) * (w[1].time - w[0].time)).sum();
    assert!((impulse / (2.0 * r.mass * speed) - 1.0).abs() < 0.08, "{impulse}");
}

#[test]
fn a_viscous_column_between_walls_starts_as_poiseuille_flow_does() {
    let (nu, gravity, time) = (0.125, 1.0, 0.4);
    let mut input = tank([1.0, 6.0], block([0.0, 3.0], [1.0, 5.4]), 1.0 / 16.0, time);
    (input.gravity, input.viscosity, input.no_slip, input.sound_speed, input.pictures) = (gravity, nu * WATER, true, Some(10.0), 1);
    let r = solve(&input);
    let exact = |x: f64| -> f64 {
        let series: f64 =
            (0..20).map(|j| f64::from(2 * j + 1) * PI).map(|n| 4.0 * gravity / (nu * n.powi(3)) * (n * x).sin() * (-nu * n * n * time).exp()).sum();
        0.5 * gravity / nu * x * (1.0 - x) - series
    };
    let (_, drops) = &r.pictures[0];
    let middle = r.rows.last().unwrap().centre[1];
    let inner: Vec<_> = drops.iter().filter(|d| (d.position[1] - middle).abs() < 0.3).collect();
    let square: f64 = inner.iter().map(|d| (-d.velocity[1] - exact(d.position[0])).powi(2)).sum();
    let error = (square / inner.len() as f64).sqrt() / exact(0.5);
    assert!(inner.len() > 100 && error < 0.04, "{error}");
}

/// A column a × 2a against the wall: the front's times between its stations 1.44 a, 3 a and 4.11 a, in units
/// of √(a/2g), and the column's height at t√(g/a) = 1 and 2.
#[test]
fn a_breaking_dam_follows_martin_and_moyce() {
    let (a, g): (f64, f64) = (0.05715, 9.81);
    let mut input = tank([5.0 * a, 3.0 * a], block([0.0; 2], [a, 2.0 * a]), a / 12.0, 2.6 * (a / g).sqrt());
    (input.gravity, input.rows, input.pictures) = (g, 200, 13);
    let r = solve(&input);
    let arrives = |z: f64| {
        let w = r.rows.windows(2).find(|w| w[1].front >= z * a).unwrap();
        let share = (z * a - w[0].front) / (w[1].front - w[0].front);
        (w[0].time + share * (w[1].time - w[0].time)) * (2.0 * g / a).sqrt()
    };
    let start = arrives(1.44);
    for (z, measured) in [(3.0, 1.32), (4.11, 2.14)] {
        assert!(((arrives(z) - start) / measured - 1.0).abs() < 0.06, "{z}: {} vs {measured}", arrives(z) - start);
    }
    for (picture, measured) in [(4, 0.806), (9, 0.5)] {
        let (t, drops) = &r.pictures[picture];
        assert!((t * (g / a).sqrt() - if picture == 4 { 1.0 } else { 2.0 }).abs() < 1e-9);
        let top = drops.iter().filter(|d| d.position[0] < a / 6.0).map(|d| d.position[1]).fold(0.0, f64::max) + a / 24.0;
        assert!((top / (2.0 * a) - measured).abs() < 0.04, "{top} vs {measured}");
    }
}

/// Liquid poured over a box in a closed tank stays in it, and one thread or eight give the same.
#[test]
fn liquid_stays_in_a_tank_with_a_box_whatever_the_threads() {
    let mut input = tank([1.0, 0.8], block([0.0; 2], [0.3, 0.6]), 0.03, 0.8);
    (input.lid, input.boxes, input.gauges) = (true, vec![[[0.6, 0.0], [0.75, 0.2]]], vec![[0.6, 0.1]]);
    let r = solve(&input);
    let last = r.rows.last().unwrap();
    assert!(r.spilled == 0.0 && last.front <= 1.03 && last.top <= 0.83, "{last:?}");
    // The box takes the blow.
    assert!(r.peak_forces.len() == 5 && r.peak_forces[4].value > 0.0 && r.peak_pressures[0].time > 0.1, "{:?}", r.peak_forces);
    let one = fieldcraft_parallel::with_threads(1, || solve(&input));
    assert_eq!(one, r);
}

#[test]
fn liquid_thrown_over_the_wall_is_reported() {
    let thrown = LiquidBlock { velocity: [1.0, 4.0], ..block([0.5, 0.3], [0.9, 0.46]) };
    let r = solve(&tank([1.0, 0.5], thrown, 0.04, 0.3));
    assert!(
        r.spilled > 0.2 * r.mass && r.spilled < 0.8 * r.mass && r.warnings.iter().any(|w| w.contains("over the walls")),
        "{} {:?}",
        r.spilled,
        r.warnings
    );
}

#[test]
fn what_cannot_be_followed_is_refused() {
    let good = tank([1.0, 1.0], block([0.0; 2], [0.5, 0.5]), 0.05, 0.1);
    type Change = fn(&mut SplashInput);
    let refused: [(Change, &str); 17] = [
        (|i| i.tank[0] = 0.0, "width"),
        (|i| i.density = f64::NAN, "density"),
        (|i| i.spacing = -1.0, "spacing"),
        (|i| i.time = f64::INFINITY, "time"),
        (|i| i.viscosity = -1.0, "viscosity"),
        (|i| i.sound_speed = Some(0.0), "sound speed"),
        (|i| i.shake = Some(Shake { amplitude: 0.0, frequency: 1.0 }), "amplitude"),
        (|i| i.liquid.clear(), "bodies of liquid"),
        (|i| i.liquid[0].high = [2.0, 0.5], "inside the tank"),
        (|i| i.liquid[0].high = [0.1, 0.5], "spacings across"),
        (|i| i.liquid[0].velocity = [f64::NAN, 0.0], "velocity"),
        (|i| i.boxes = vec![[[0.4, 0.0], [0.7, 0.3]]], "overlap"),
        (|i| i.boxes = vec![[[0.7, 0.0], [0.75, 0.3]]], "spacings across"),
        (|i| i.gravity = 0.0, "nothing moves"),
        (|i| i.rows = MAX_ROWS + 1, "rows"),
        (|i| i.gauges = vec![[f64::NAN, 0.0]], "gauge"),
        (|i| i.sound_speed = Some(1e200), "sound speed"),
    ];
    for (change, says) in refused {
        let mut input = good.clone();
        change(&mut input);
        let e = solve_splash(&input).unwrap_err().to_string();
        assert!(e.contains(says), "{says}: {e}");
    }
    let limits: [Change; 4] = [|i| i.spacing = 1e-5, |i| i.time = 1e9, |i| i.viscosity = 1e12, |i| (i.tank, i.pictures) = ([1e9, 1.0], 0)];
    for change in limits {
        let mut input = good.clone();
        change(&mut input);
        assert!(matches!(solve_splash(&input), Err(Error::Limit(_))));
    }
}
