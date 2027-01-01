//! The plasma in a plane against an exact wave, the shock tube's own solver, and what must be kept.

use fieldcraft_model::VACUUM_PERMEABILITY;
use fieldcraft_solver::plasma::{FieldWave, GasState, PlasmaInput, PlasmaResult, Region, Shape, Turns, VelocityWave, solve_plasma};
use fieldcraft_solver::shock_tube::{Symmetry, TubeInput, solve_shock_tube};

/// A field in units of √μ₀, in teslas.
fn tesla(b: f64) -> f64 {
    b * VACUUM_PERMEABILITY.sqrt()
}

fn still(density: f64, pressure: f64) -> GasState {
    GasState { density, pressure, velocity: [0.0; 3], magnetic: [0.0; 3] }
}

fn plane(size: [f64; 2], cells: [usize; 2], heat_ratio: f64, background: GasState, duration: f64) -> PlasmaInput {
    PlasmaInput {
        size,
        cells,
        heat_ratio,
        background,
        regions: Vec::new(),
        velocity_waves: Vec::new(),
        field_waves: Vec::new(),
        periodic: [true; 2],
        duration,
        gauges: Vec::new(),
        readings: 2,
    }
}

fn kept(r: &PlasmaResult) {
    assert!((r.mass[1] / r.mass[0] - 1.0).abs() < 1e-12, "{:?}", r.mass);
    let all = |k: usize| r.energies[k].kinetic + r.energies[k].internal + r.energies[k].magnetic;
    assert!((all(r.energies.len() - 1) / all(0) - 1.0).abs() < 1e-12, "{:?}", r.energies);
    assert!(r.divergence < 1e-12, "{}", r.divergence);
}

/// A circularly polarised Alfvén wave is an exact solution of any height, that travels along the field with its speed
/// (G. Tóth, J. Comput. Phys. 161:605–652, 2000, §6.3.1). Here oblique to the grid, once round the rectangle: the mean
/// distance from the start falls with the square of the cells.
#[test]
fn an_alfven_wave_comes_back() {
    let (along, height) = (1.0, 0.1);
    let error = |n: usize| {
        // The way the wave goes: one period along each side is one wavelength of 1.
        let angle = 0.5f64.atan();
        let k = [angle.sin(), angle.cos()];
        let background = GasState { magnetic: [tesla(along * k[0]), tesla(along * k[1]), 0.0], ..still(1.0, 0.1) };
        let mut input = plane([1.0 / k[0], 1.0 / k[1]], [2 * n, n], 5.0 / 3.0, background, 1.0);
        let turns = |phase: f64| Turns { periods: [1, 1], phase };
        let quarter = std::f64::consts::FRAC_PI_2;
        input.velocity_waves = vec![
            VelocityWave { amplitude: [-k[1] * height, k[0] * height, 0.0], turns: turns(0.0) },
            VelocityWave { amplitude: [0.0, 0.0, height], turns: turns(quarter) },
        ];
        input.field_waves = vec![
            FieldWave { amplitude: [tesla(height), 0.0], turns: turns(0.0) },
            FieldWave { amplitude: [0.0, tesla(height)], turns: turns(quarter) },
        ];
        let r = solve_plasma(&input).unwrap();
        kept(&r);
        let cells = r.state.iter().enumerate().map(|(c, s)| {
            let (i, j) = (c % (2 * n), c / (2 * n));
            let phase = std::f64::consts::TAU * ((i as f64 + 0.5) / (2 * n) as f64 + (j as f64 + 0.5) / n as f64);
            let across = s.velocity[1] * k[0] - s.velocity[0] * k[1];
            let field = s.magnetic[2] / tesla(1.0);
            (across - height * phase.sin()).abs() + (field - height * phase.cos()).abs()
        });
        cells.sum::<f64>() / r.state.len() as f64
    };
    let (coarse, fine) = (error(32), error(64));
    assert!(fine < 0.003, "{fine}");
    assert!(coarse / fine > 3.0, "{coarse} {fine}");
}

/// S. A. Orszag, C.-M. Tang, J. Fluid Mech. 90:129–143, 1979, as a compressible flow with shocks: turned half round it
/// is itself, before and after.
#[test]
fn the_orszag_tang_vortex_keeps_its_symmetry_mass_and_energy() {
    use std::f64::consts::PI;
    let n = 64;
    let field = 1.0 / (4.0 * PI).sqrt();
    let mut input = plane([1.0; 2], [n; 2], 5.0 / 3.0, still(25.0 / (36.0 * PI), 5.0 / (12.0 * PI)), 0.5);
    let turns = |periods: [i32; 2]| Turns { periods, phase: 0.0 };
    input.velocity_waves =
        vec![VelocityWave { amplitude: [-1.0, 0.0, 0.0], turns: turns([0, 1]) }, VelocityWave { amplitude: [0.0, 1.0, 0.0], turns: turns([1, 0]) }];
    // Bₓ = −B sin 2πy, B_y = B sin 4πx.
    input.field_waves =
        vec![FieldWave { amplitude: [tesla(field), 0.0], turns: turns([0, 1]) }, FieldWave { amplitude: [tesla(field), 0.0], turns: turns([2, 0]) }];
    let r = solve_plasma(&input).unwrap();
    kept(&r);
    for (a, b) in r.state.iter().zip(r.state.iter().rev()) {
        assert!((a.density - b.density).abs() < 1e-9 && (a.velocity[0] + b.velocity[0]).abs() < 1e-9, "{a:?} {b:?}");
    }
    // Shocks have squeezed the gas, which began at 0.221, and turned motion into heat.
    let most = r.state.iter().map(|s| s.density).fold(0.0, f64::max);
    assert!((0.4..0.55).contains(&most), "{most}");
    let (first, last) = (r.energies[0], r.energies[r.energies.len() - 1]);
    assert!(last.internal > first.internal && last.kinetic < first.kinetic, "{first:?} {last:?}");
}

/// A tube laid along x, or along y, does what the solver in one dimension does.
#[test]
fn a_tube_along_a_side_is_the_shock_tube() {
    let n = 200;
    let (left, right) = (still(1.0, 1.0), still(0.125, 0.1));
    let field = [tesla(0.75), tesla(0.5), tesla(0.25)];
    let with = |s: GasState| GasState { magnetic: field, ..s };
    let tube = solve_shock_tube(&TubeInput {
        symmetry: Symmetry::Plane,
        left: with(left),
        right: with(right),
        heat_ratio: 2.0,
        length: 1.0,
        diaphragm: 0.5,
        duration: 0.1,
        cells: n,
        closed: false,
        gauges: Vec::new(),
        readings: 2,
    })
    .unwrap();
    let wide = 4.0 / n as f64;
    let mut input = plane([1.0, wide], [n, 4], 2.0, with(right), 0.1);
    input.periodic = [false, true];
    let region = |size: [f64; 2]| Region { shape: Shape::Rectangle { corner: [0.0; 2], size }, density: 1.0, pressure: 1.0, velocity: [0.0; 3] };
    input.regions = vec![region([0.5, wide])];
    let lying = solve_plasma(&input).unwrap();
    assert!(lying.divergence < 1e-12);
    let mean = |of: &dyn Fn(&GasState) -> f64| (0..n).map(|i| (of(&lying.state[i]) - of(&tube.state[i])).abs()).sum::<f64>() / n as f64;
    // Only the time steps differ.
    assert!(mean(&|s| s.density) < 1e-3 && mean(&|s| s.pressure) < 1e-3, "{} {}", mean(&|s| s.density), mean(&|s| s.pressure));
    assert!(mean(&|s| s.velocity[0]) < 2e-3 && mean(&|s| s.magnetic[1] / tesla(1.0)) < 2e-3);

    // The same, mirrored in the diagonal.
    let swap = |v: [f64; 3]| [v[1], v[0], v[2]];
    input.size = [wide, 1.0];
    input.cells = [4, n];
    input.periodic = [true, false];
    input.background.magnetic = swap(field);
    input.regions = vec![region([wide, 0.5])];
    let standing = solve_plasma(&input).unwrap();
    for i in 0..n {
        let (a, b) = (&lying.state[i], &standing.state[4 * i]);
        let velocity = swap(b.velocity);
        assert!((a.density - b.density).abs() < 1e-9 && (0..3).all(|k| (a.velocity[k] - velocity[k]).abs() < 1e-9), "{i}: {a:?} {b:?}");
    }
}

/// A bursting cylinder on square cells is the one that the radius alone gives, as fine as the cells let it be, and the
/// same along the axes as between them.
#[test]
fn a_bursting_cylinder_stays_round() {
    let radius = 0.1;
    let exact = solve_shock_tube(&TubeInput {
        symmetry: Symmetry::Cylinder,
        left: still(1.0, 10.0),
        right: still(1.0, 1.0),
        heat_ratio: 1.4,
        length: 0.5,
        diaphragm: radius,
        duration: 0.15,
        cells: 1000,
        closed: false,
        gauges: Vec::new(),
        readings: 2,
    })
    .unwrap();
    let n = 100;
    let mut input = plane([1.0; 2], [n; 2], 1.4, still(1.0, 1.0), 0.15);
    input.periodic = [false; 2];
    input.regions = vec![Region { shape: Shape::Circle { centre: [0.5; 2], radius }, density: 1.0, pressure: 10.0, velocity: [0.0; 3] }];
    input.gauges = vec![[0.8, 0.5]];
    input.readings = 30;
    let r = solve_plasma(&input).unwrap();
    let (mut off, mut count) = ([0.0; 2], 0.0);
    for (c, s) in r.state.iter().enumerate() {
        let [x, y] = [c % n, c / n].map(|k| (k as f64 + 0.5) / n as f64 - 0.5);
        let at = x.hypot(y);
        if at < 0.49 {
            let want = exact.state[((at * 2000.0) as usize).min(999)];
            off[0] += (s.density - want.density).abs();
            off[1] += (s.pressure - want.pressure).abs();
            count += 1.0;
        }
    }
    // Behind the shock the density is up to 1.9 and the pressure up to 2.5.
    assert!(off[0] / count < 0.06 && off[1] / count < 0.065, "{off:?} {count}");
    // The shock passes the gauge, 0.3 from the middle.
    let gauge = &r.gauges[0];
    assert_eq!(gauge[0].state.pressure, 1.0);
    assert!(gauge.iter().any(|g| g.state.pressure > 1.5), "{gauge:?}");
}

#[test]
fn what_is_not_a_plasma_is_refused() {
    let good = plane([1.0; 2], [8; 2], 1.4, still(1.0, 1.0), 0.1);
    assert!(solve_plasma(&good).is_ok());
    let refused = |change: &dyn Fn(&mut PlasmaInput)| {
        let mut input = good.clone();
        change(&mut input);
        assert!(solve_plasma(&input).is_err(), "{input:?}");
    };
    let wave = |periods: [i32; 2], amplitude: f64| FieldWave { amplitude: [amplitude, 0.0], turns: Turns { periods, phase: 0.0 } };
    refused(&|i| i.size[0] = 0.0);
    refused(&|i| i.cells = [3, 8]);
    refused(&|i| i.cells = [4000, 4000]);
    refused(&|i| i.heat_ratio = 1.0);
    refused(&|i| i.background.density = -1.0);
    refused(&|i| i.background.magnetic[2] = f64::NAN);
    refused(&|i| i.background.velocity[0] = 1e8);
    refused(&|i| i.duration = 1e12);
    refused(&|i| i.field_waves = vec![wave([0, 0], 1.0)]);
    refused(&|i| i.field_waves = vec![wave([i32::MIN, 0], 1.0)]);
    refused(&|i| i.field_waves = vec![wave([1, 0], f64::INFINITY)]);
    // Eight cells hold four periods.
    refused(&|i| i.field_waves = vec![wave([0, -5], 1e-6)]);
    refused(&|i| i.velocity_waves = vec![VelocityWave { amplitude: [1e-3, 0.0, 0.0], turns: Turns { periods: [5, 0], phase: 0.0 } }]);
    assert!(solve_plasma(&PlasmaInput { field_waves: vec![wave([0, -4], 1e-6)], ..good.clone() }).is_ok());
    refused(&|i| i.gauges = vec![[2.0, 0.5]]);
    refused(&|i| i.readings = 1);
    refused(&|i| {
        let shape = Shape::Circle { centre: [0.5; 2], radius: -1.0 };
        i.regions = vec![Region { shape, density: 1.0, pressure: 1.0, velocity: [0.0; 3] }];
    });
}
