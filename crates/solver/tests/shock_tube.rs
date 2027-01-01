//! The shock tube against exact solutions: gas dynamics' Riemann problem, that of a plasma across its field, the
//! shock that a closed end sends back, an oblique magnetised shock and a rotational discontinuity.

use fieldcraft_model::VACUUM_PERMEABILITY;
use fieldcraft_solver::cavity::SPEED_OF_LIGHT;
use fieldcraft_solver::shock_tube::{GasState, Symmetry, TubeInput, TubeResult, solve_shock_tube};

/// A state from a pressure, a velocity and a field in units of √μ₀.
fn state(density: f64, pressure: f64, velocity: [f64; 3], field: [f64; 3]) -> GasState {
    GasState { density, pressure, velocity, magnetic: field.map(|b| b * VACUUM_PERMEABILITY.sqrt()) }
}

fn still(density: f64, pressure: f64) -> GasState {
    state(density, pressure, [0.0; 3], [0.0; 3])
}

/// A tube of length 1 with its diaphragm in the middle.
fn tube(left: GasState, right: GasState, heat_ratio: f64, duration: f64, cells: usize) -> TubeInput {
    TubeInput {
        symmetry: Symmetry::Plane,
        left,
        right,
        heat_ratio,
        length: 1.0,
        diaphragm: 0.5,
        duration,
        cells,
        closed: false,
        gauges: Vec::new(),
        readings: 2,
    }
}

/// The mean distance of the end's states from `want`, both by `of`.
fn error(r: &TubeResult, of: impl Fn(&GasState) -> f64, want: impl Fn(f64) -> f64) -> f64 {
    r.position.iter().zip(&r.state).map(|(x, s)| (of(s) - want(*x)).abs()).sum::<f64>() / r.position.len() as f64
}

/// The exact solution of gas dynamics' Riemann problem at x/t = `at` (E. F. Toro, *Riemann Solvers and Numerical Methods
/// for Fluid Dynamics*, 3rd ed., Springer 2009, §4.2–4.5): density, velocity and pressure, from those on each side.
fn riemann(left: [f64; 3], right: [f64; 3], g: f64, at: f64) -> [f64; 3] {
    let sound = |[r, _, p]: [f64; 3]| (g * p / r).sqrt();
    // How much a wave to the pressure p changes the velocity.
    let change = |p: f64, side: [f64; 3]| {
        let [r, _, q] = side;
        if p > q {
            (p - q) * (2.0 / ((g + 1.0) * r) / (p + (g - 1.0) / (g + 1.0) * q)).sqrt()
        } else {
            2.0 * sound(side) / (g - 1.0) * ((p / q).powf((g - 1.0) / (2.0 * g)) - 1.0)
        }
    };
    let (mut low, mut high) = (1e-9 * left[2].min(right[2]), 1e3 * left[2].max(right[2]));
    for _ in 0..200 {
        let p = (low * high).sqrt();
        if change(p, left) + change(p, right) + right[1] - left[1] > 0.0 { high = p } else { low = p }
    }
    let p = low;
    let u = 0.5 * (left[1] + right[1] + change(p, right) - change(p, left));
    // The wave on this side of the contact, seen as moving to the right.
    let (sign, [r, v, q]) = if at < u { (-1.0, left) } else { (1.0, right) };
    let (c, v, u1, at) = (sound([r, v, q]), sign * v, sign * u, sign * at);
    let ratio = p / q;
    let [density, velocity, pressure] = if p > q {
        let k = (g - 1.0) / (g + 1.0);
        let speed = v + c * ((g + 1.0) / (2.0 * g) * ratio + (g - 1.0) / (2.0 * g)).sqrt();
        if at > speed { [r, v, q] } else { [r * (ratio + k) / (k * ratio + 1.0), u1, p] }
    } else {
        let (head, tail) = (v + c, u1 + c * ratio.powf((g - 1.0) / (2.0 * g)));
        if at >= head {
            [r, v, q]
        } else if at <= tail {
            [r * ratio.powf(1.0 / g), u1, p]
        } else {
            let a = (2.0 - (g - 1.0) / c * (v - at)) / (g + 1.0);
            [r * a.powf(2.0 / (g - 1.0)), 2.0 / (g + 1.0) * (-c + (g - 1.0) / 2.0 * v + at), q * a.powf(2.0 * g / (g - 1.0))]
        }
    };
    [density, sign * velocity, pressure]
}

/// Sod's tube (G. A. Sod, J. Comput. Phys. 27:1–31, 1978): a rarefaction, a contact and a shock.
#[test]
fn a_gas_follows_its_exact_solution() {
    let mut coarse = f64::INFINITY;
    for cells in [200, 400] {
        let r = solve_shock_tube(&tube(still(1.0, 1.0), still(0.125, 0.1), 1.4, 0.2, cells)).unwrap();
        let exact = |x: f64| riemann([1.0, 0.0, 1.0], [0.125, 0.0, 0.1], 1.4, (x - 0.5) / 0.2);
        let errors =
            [error(&r, |s| s.density, |x| exact(x)[0]), error(&r, |s| s.velocity[0], |x| exact(x)[1]), error(&r, |s| s.pressure, |x| exact(x)[2])];
        eprintln!("{cells} cells: {errors:.5?} in density, velocity and pressure, {} steps", r.steps);
        assert!(errors[0] < 0.65 * coarse, "it converges");
        coarse = errors[0];
        if cells == 400 {
            assert!(errors[0] < 2e-3 && errors[1] < 3.5e-3 && errors[2] < 1.3e-3, "{errors:?}");
        }
        assert!((r.speeds[0].sound - 1.4f64.sqrt()).abs() < 1e-14 && r.speeds[0].alfven == 0.0 && r.speeds[0].fast == r.speeds[0].sound);
        assert_eq!(r.arrived, [false, false]);
        assert!(r.state.iter().all(|s| s.magnetic == [0.0; 3] && s.velocity[1] == 0.0));
    }
}

/// Across a magnetic field the equations with γ = 2 are gas dynamics', the pressure p + B²/2μ₀ in place of p: both that
/// and the energy, p/(γ − 1) + B²/2μ₀, are the same function of it, and the field moves with the gas.
#[test]
fn a_plasma_across_its_field_is_a_gas_of_two_pressures() {
    let left = state(1.0, 0.6, [0.0; 3], [0.0, 1.0, 0.3]);
    let right = state(0.3, 0.1, [0.0; 3], [0.0, 0.2, -0.4]);
    let total = |s: &GasState| s.pressure + 0.5 * s.magnetic.iter().map(|b| b * b).sum::<f64>() / VACUUM_PERMEABILITY;
    let r = solve_shock_tube(&tube(left, right, 2.0, 0.15, 400)).unwrap();
    let exact = |x: f64| riemann([1.0, 0.0, total(&left)], [0.3, 0.0, total(&right)], 2.0, (x - 0.5) / 0.15);
    let errors = [error(&r, |s| s.density, |x| exact(x)[0]), error(&r, total, |x| exact(x)[2])];
    eprintln!("{errors:.5?} in density and total pressure");
    assert!(errors[0] < 2e-3 && errors[1] < 1.8e-3, "{errors:?}");
    // The field is frozen into the gas, B/ρ being 1 on the left of the contact and 2/3 on its right.
    let frozen: Vec<f64> = r.state.iter().map(|s| s.magnetic[1] / VACUUM_PERMEABILITY.sqrt() / s.density).collect();
    assert!(frozen.iter().all(|q| *q > 0.66 && *q < 1.001), "{frozen:?}");
    let away = frozen.iter().filter(|q| (*q - 1.0).abs() > 0.02 && (*q * 1.5 - 1.0).abs() > 0.02).count();
    assert!(away < 12, "{away} cells of the contact");
}

/// A shock that meets a closed end goes back and leaves the gas at rest behind it, at the pressure
/// p₅ = p₂ ((3γ − 1) p₂/p₁ − (γ − 1))/((γ − 1) p₂/p₁ + γ + 1) (H. W. Liepmann, A. Roshko, *Elements of Gasdynamics*, Wiley 1957,
/// §3.6). A closed tube keeps its mass and its energy.
#[test]
fn a_closed_end_sends_the_shock_back() {
    let g = 1.4;
    let input = TubeInput { closed: true, gauges: vec![1.0, 0.8], readings: 41, ..tube(still(1.0, 1.0), still(0.125, 0.1), g, 0.4, 200) };
    let r = solve_shock_tube(&input).unwrap();
    let ratio = riemann([1.0, 0.0, 1.0], [0.125, 0.0, 0.1], g, 1.0)[2] / 0.1;
    let want = 0.1 * ratio * ((3.0 * g - 1.0) * ratio - (g - 1.0)) / ((g - 1.0) * ratio + g + 1.0);
    let wall = &r.gauges[0];
    let last = wall.last().unwrap();
    assert!((last.state.pressure / want - 1.0).abs() < 1e-3 && last.state.velocity[0].abs() < 1e-3, "{last:?} vs {want}");
    assert!((want - 0.7804).abs() < 1e-4);
    assert_eq!((wall[0].time, last.time), (0.0, 0.4));
    assert!(wall.len() > 35 && wall.len() <= 42 && wall.windows(2).all(|w| w[0].time < w[1].time));
    // The shock passes the other gauge at its speed, 1.752.
    let passes = r.gauges[1].iter().find(|x| x.state.pressure > 0.2).unwrap().time;
    assert!((passes - 0.3 / 1.752).abs() < 0.012, "{passes}");
    let mean = |of: &dyn Fn(&GasState) -> f64| r.state.iter().map(of).sum::<f64>() / 200.0;
    let energy = mean(&|s| s.pressure / (g - 1.0) + 0.5 * s.density * s.velocity[0] * s.velocity[0]);
    assert!((mean(&|s| s.density) - 0.5625).abs() < 1e-12 && (energy - 1.375).abs() < 1e-12, "{energy}");
    assert_eq!(r.arrived, [false, true]);
}

/// A fast shock into a plasma at rest whose field is at an angle. With S its speed and a² = Bₓ²/ρ₁ the mass, the
/// momentum and the field's jump conditions give the state behind it from the ratio of the densities, and the energy's gives that
/// (J. P. Goedbloed, S. Poedts, *Principles of Magnetohydrodynamics*, Cambridge 2004, §4.5).
#[test]
fn an_oblique_shock_keeps_its_jump_and_its_speed() {
    let g = 5.0 / 3.0;
    let (r1, p1, along, b1, speed) = (1.0, 0.5, 0.6, 0.7, 2.2);
    // Density, velocity along and across in the shock's frame, pressure and field.
    let behind = |ratio: f64| {
        let a = along * along / r1;
        let b = b1 * ratio * (speed * speed - a) / (speed * speed - ratio * a);
        let p = p1 + r1 * speed * speed * (1.0 - 1.0 / ratio) + 0.5 * (b1 * b1 - b * b);
        [r1 * ratio, speed / ratio, along * (b - b1) / (r1 * speed), p, b]
    };
    let energy = |[r, u, v, p, b]: [f64; 5]| (g / (g - 1.0) * p + 0.5 * r * (u * u + v * v) + b * b) * u - along * b * v;
    let before = energy([r1, speed, 0.0, p1, b1]);
    let (mut low, mut high) = (1.0001, (g + 1.0) / (g - 1.0));
    let sign = (energy(behind(low)) - before).signum();
    for _ in 0..200 {
        let ratio = 0.5 * (low + high);
        if (energy(behind(ratio)) - before) * sign > 0.0 { low = ratio } else { high = ratio }
    }
    let [r2, u2, v2, p2, b2] = behind(low);
    assert!(low > 2.0 && low < 2.1, "a shock: {low}");
    // The plasma at rest on the left, so the shock goes left.
    let left = state(r1, p1, [0.0; 3], [along, b1, 0.0]);
    let right = state(r2, p2, [u2 - speed, v2, 0.0], [along, b2, 0.0]);
    let r = solve_shock_tube(&TubeInput { diaphragm: 0.7, ..tube(left, right, g, 0.15, 400) }).unwrap();
    let place = 0.7 - speed * 0.15;
    let share = |of: &dyn Fn(&GasState) -> f64| {
        let (a, b) = (of(&left), of(&right));
        error(&r, of, |x| if x < place { a } else { b }) / (b - a).abs()
    };
    let errors = [share(&|s| s.density), share(&|s| s.pressure), share(&|s| s.magnetic[1]), share(&|s| s.velocity[1])];
    eprintln!("{errors:.5?} of the jumps in density, pressure, field and transverse velocity");
    assert!(errors.iter().all(|e| *e < 5e-3), "{errors:?}");
    assert!((r.state[175].pressure / p2 - 1.0).abs() < 1e-3, "behind the shock: {:?}", r.state[175]);
    assert!(r.speeds[0].fast < speed && r.speeds[0].fast > r.speeds[0].sound);
}

/// A rotational discontinuity turns the field and the transverse velocity together, **v** by the change of **B**/√(μ₀ρ), and
/// goes along the field at Bₓ/√(μ₀ρ), against it here, with the density and the pressure as they were.
#[test]
fn a_turn_of_the_field_travels_at_the_alfven_speed() {
    let (b0, angle, duration) = (0.8, 1.2f64, 0.3);
    let turned = [b0 * angle.cos(), b0 * angle.sin()];
    let left = state(1.0, 0.5, [0.0; 3], [1.0, b0, 0.0]);
    let right = state(1.0, 0.5, [0.0, turned[0] - b0, turned[1]], [1.0, turned[0], turned[1]]);
    let r = solve_shock_tube(&tube(left, right, 5.0 / 3.0, duration, 400)).unwrap();
    let field = |s: &GasState| s.magnetic[2] / VACUUM_PERMEABILITY.sqrt();
    let e = error(&r, field, |x| if x < 0.5 - duration { 0.0 } else { turned[1] });
    eprintln!("{e:.2e} in the field");
    assert!(e < 8e-3, "{e}");
    assert!((r.speeds[0].alfven - (1.0 + b0 * b0).sqrt()).abs() < 1e-12);
}

/// M. Brio and C. C. Wu's tube (J. Comput. Phys. 75:400–422, 1988), with a field along it that the transverse one reverses
/// across: every wave of the equations, on a coarse and a fine grid.
#[test]
fn brio_and_wus_tube_converges() {
    let left = state(1.0, 1.0, [0.0; 3], [0.75, 1.0, 0.0]);
    let right = state(0.125, 0.1, [0.0; 3], [0.75, -1.0, 0.0]);
    let run = |cells| solve_shock_tube(&tube(left, right, 2.0, 0.1, cells)).unwrap();
    let fine = run(1600);
    let apart = |r: &TubeResult| {
        let many = 1600 / r.state.len();
        let mean = |i: usize| fine.state[i * many..(i + 1) * many].iter().map(|s| s.density).sum::<f64>() / many as f64;
        r.state.iter().enumerate().map(|(i, s)| (s.density - mean(i)).abs()).sum::<f64>() / r.state.len() as f64
    };
    let (coarse, middle) = (apart(&run(200)), apart(&run(400)));
    eprintln!("{coarse:.2e} and {middle:.2e} from 1600 cells");
    assert!(middle < 0.65 * coarse && middle < 4e-3, "{coarse} {middle}");
    // The other way round it is the mirror image.
    let flip = |s: GasState| GasState { magnetic: [-s.magnetic[0], s.magnetic[1], s.magnetic[2]], ..s };
    let (there, back) = (run(200), solve_shock_tube(&tube(flip(right), flip(left), 2.0, 0.1, 200)).unwrap());
    for (a, b) in there.state.iter().zip(back.state.iter().rev()) {
        assert!((a.density - b.density).abs() < 1e-9 && (a.velocity[0] + b.velocity[0]).abs() < 1e-9, "{a:?} vs {b:?}");
    }
}

#[test]
fn what_it_cannot_follow_is_refused() {
    let good = tube(still(1.0, 1e5), still(0.125, 1e4), 1.4, 1e-3, 100);
    solve_shock_tube(&good).unwrap();
    let with = |change: &dyn Fn(&mut TubeInput)| {
        let mut input = good.clone();
        change(&mut input);
        solve_shock_tube(&input).unwrap_err().to_string()
    };
    let cases: [(&dyn Fn(&mut TubeInput), &str); 13] = [
        (&|i| i.left.density = 0.0, "density"),
        (&|i| i.right.pressure = f64::NAN, "pressure"),
        (&|i| i.right.velocity[1] = f64::INFINITY, "velocity"),
        (&|i| i.right.magnetic[0] = 1.0, "along the tube"),
        (&|i| i.heat_ratio = 1.0, "specific heats"),
        (&|i| i.duration = 0.0, "duration"),
        (&|i| i.duration = 1e12, "cells times steps"),
        (&|i| i.diaphragm = 1.0, "diaphragm"),
        (&|i| i.cells = 5, "cells"),
        (&|i| i.gauges = vec![2.0], "gauges"),
        (&|i| i.readings = 1, "readings"),
        (&|i| i.left.pressure = 1e300, "speed of light"),
        (
            &|i| {
                i.closed = true;
                (i.left.magnetic[0], i.right.magnetic[0]) = (0.1, 0.1);
            },
            "closed ends",
        ),
    ];
    for (change, says) in cases {
        let e = with(change);
        assert!(e.contains(says), "{says}: {e}");
    }
}

#[test]
fn a_state_reached_by_the_last_step_is_checked_for_speed() {
    // Two streams of 0.09 c meet: each is below a tenth of the speed of light, and what the one step makes of them is above it.
    let stream = |v: f64| state(1.0, 1e10, [v * SPEED_OF_LIGHT, 0.0, 0.0], [0.0; 3]);
    let input = tube(stream(0.09), stream(-0.09), 1.4, 3.690085536559394e-10, 10);
    let message = solve_shock_tube(&input).unwrap_err().to_string();
    assert!(message.contains("speed of light"), "{message}");
    assert_eq!(solve_shock_tube(&TubeInput { duration: 0.1 * input.duration, ..input }).unwrap().steps, 1);
}

/// The cell that the diaphragm cuts holds a mean of the two states: the states themselves are checked, and an end that
/// starts as such a mean and stays so has seen no wave.
#[test]
fn a_cut_cell_hides_no_speed_and_is_no_arrival() {
    let fast = TubeInput { diaphragm: 0.001, ..tube(still(1.0, 1e16), still(1.0, 1.0), 1.4, 1e-12, 10) };
    assert!(solve_shock_tube(&fast).unwrap_err().to_string().contains("speed of light"));
    let rest = TubeInput { diaphragm: 0.01, ..tube(still(1.0, 1.0), still(2.0, 1.0), 1.4, 0.01, 10) };
    assert_eq!(solve_shock_tube(&rest).unwrap().arrived, [false, false]);
}

/// Noh's implosion (W. F. Noh, J. Comput. Phys. 72:78–120, 1987): a cold gas of density 1 that falls at the speed 1 on an axis
/// or a centre, for γ = 5/3. A shock runs out at 1/3; within it the gas is at rest with the density 4^d and the pressure
/// 4^d/3, and outside its density is (1 + t/r)^(d − 1). The innermost cells keep an error of the density from the start.
#[test]
fn a_gas_falls_on_an_axis_and_on_a_centre() {
    for (symmetry, d) in [(Symmetry::Cylinder, 2), (Symmetry::Sphere, 3)] {
        let falls = state(1.0, 1e-6, [-1.0, 0.0, 0.0], [0.0; 3]);
        let r = solve_shock_tube(&TubeInput { symmetry, ..tube(falls, falls, 5.0 / 3.0, 0.6, 400) }).unwrap();
        let dense = 4f64.powi(d);
        let within: Vec<&GasState> = r.position.iter().zip(&r.state).filter(|(x, _)| (0.05..0.18).contains(*x)).map(|(_, s)| s).collect();
        let mean = |of: fn(&GasState) -> f64| within.iter().map(|s| of(s)).sum::<f64>() / within.len() as f64;
        assert!((mean(|s| s.density) / dense - 1.0).abs() < 0.025, "{symmetry:?} {}", mean(|s| s.density));
        assert!((mean(|s| s.pressure) / (dense / 3.0) - 1.0).abs() < 0.02, "{symmetry:?} {}", mean(|s| s.pressure));
        assert!(within.iter().all(|s| s.velocity[0].abs() < 0.02), "{symmetry:?}");
        for (x, s) in r.position.iter().zip(&r.state).filter(|(x, _)| (0.23..0.38).contains(*x)) {
            assert!((s.density / (1.0 + 0.6 / x).powi(d - 1) - 1.0).abs() < 1e-3, "{symmetry:?} {x} {}", s.density);
        }
    }
}

/// A point explosion of the energy 0.851072 in a gas of density 1 with γ = 1.4 has its shock at the radius 1 at the time 1
/// (L. I. Sedov, *Similarity and Dimensional Methods in Mechanics*, 1959; the energy from J. R. Kamm, F. X. Timmes, *On
/// efficient generation of numerically robust Sedov solutions*, LA-UR-07-2849, 2007). Mass and energy are kept.
#[test]
fn a_point_explosion_drives_its_shock() {
    let (energy, start) = (0.851072, 0.05);
    let ball = 4.0 / 3.0 * std::f64::consts::PI;
    let hot = still(1.0, 0.4 * energy / (ball * f64::powi(start, 3)));
    let input = TubeInput { symmetry: Symmetry::Sphere, length: 1.2, diaphragm: start, ..tube(hot, still(1.0, 1e-5), 1.4, 1.0, 200) };
    let r = solve_shock_tube(&input).unwrap();
    let front = r.position.iter().zip(&r.state).filter(|(_, s)| s.density > 1.5).map(|(x, _)| *x).fold(0.0, f64::max);
    assert!((front - 1.0).abs() < 0.013, "{front}");
    // A strong shock makes the density 6 times; the cells round its peak off.
    let peak = r.state.iter().map(|s| s.density).fold(0.0, f64::max);
    assert!(peak > 4.0 && peak < 6.0, "{peak}");
    let cell = 1.2 / 200.0;
    let (mut mass, mut held) = (0.0, 0.0);
    for (x, s) in r.position.iter().zip(&r.state) {
        let volume = ball * ((x + 0.5 * cell).powi(3) - (x - 0.5 * cell).powi(3));
        mass += volume * s.density;
        held += volume * (s.pressure / 0.4 + 0.5 * s.density * s.velocity[0].powi(2));
    }
    let outside = 1e-5 / 0.4 * ball * 1.2f64.powi(3);
    assert!((mass / (ball * 1.2f64.powi(3)) - 1.0).abs() < 1e-9, "{mass}");
    assert!((held / (energy + outside) - 1.0).abs() < 1e-3, "{held}");
    assert_eq!(r.arrived, [true, false]);
}

/// A gas at rest under one pressure stays at rest, whatever its shape; fields and swirl are for the plane one.
#[test]
fn a_still_gas_stays_still_in_a_sphere() {
    let still = still(1.0, 1.0);
    for symmetry in [Symmetry::Cylinder, Symmetry::Sphere] {
        let input = TubeInput { symmetry, closed: true, ..tube(still, still, 1.4, 1.0, 50) };
        let r = solve_shock_tube(&input).unwrap();
        assert!(r.state.iter().all(|s| s.velocity[0].abs() < 1e-12 && (s.pressure - 1.0).abs() < 1e-12));
        assert_eq!(r.arrived, [false; 2]);
        for bad in [state(1.0, 1.0, [0.0, 1.0, 0.0], [0.0; 3]), state(1.0, 1.0, [0.0; 3], [0.0, 1.0, 0.0])] {
            assert!(solve_shock_tube(&TubeInput { left: bad, ..input.clone() }).is_err());
        }
    }
}
