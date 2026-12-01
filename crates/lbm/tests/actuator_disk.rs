//! Actuator-disk momentum-source zones against closed-form Rankine–Froude momentum theory
//! (Rankine 1865; Froude 1889; Leishman, *Principles of Helicopter Aerodynamics*, 2nd ed., 2006,
//! ch. 2) and discrete global linear and angular momentum conservation via Guo et al. (2002)
//! forcing.

mod common;

use common::{COLLISIONS, CUBOID_FACES, collide, cuboid, domain, model, obstacle, prepare, run_all, step};
use fieldcraft_lbm::{Choice, Flow, Limits, Setup, solve_fluid, solve_fluid_on};
use fieldcraft_model::{ActuatorDisk, Collision, FaceCondition, Outflow, Profile};

const NU: f64 = 0.05;

/// Double precision's relative round-off over the sums these checks make (some thousand terms at
/// 2.2e-16): a balance that holds exactly in the discrete equations holds to this.
const ROUND_OFF: f64 = 1e-12;

// Error allowances. A check compares a result with its theory on a grid; with the error `e1` on
// the test's grid and `e2`, `e4` on grids 2 and 4 times finer (domain, disk and viscosity fixed in
// length, dt = Δx, the theory solved again for each grid's disk area), the observed order is
// `p = log2((e1 − e2) / (e2 − e4))`, the converged error `e_ref = e4 + (e4 − e2) / (2^p − 1)`, and
// the allowance `|e_ref| + 1.25 |e1 − e_ref|`: what the theory leaves out, plus the grid's own
// error with Roache's three-grid safety factor (*J. Fluids Eng.* 116:405–413, 1994; *Verification
// and Validation in Computational Science and Engineering*, 1998). Results:
//   disk flow  e = −1.680, −1.265, −1.130 %, p = 1.62, e_ref = −1.064 %  → 1.84 %
//   wake speed e = +0.037, +0.175, +0.211 %, p = 1.92, e_ref = +0.224 %  → 0.46 %
//   axial momentum balance −0.0261, −0.0170, −0.0122 %, p = 0.91, e_ref = −0.0067 %  → 0.031 %
// The uniform duct's error does not move with the grid (it is the compressibility of the lattice
// fluid, `3 u²` for the inlet speed `u`: 0.12 % at u = 0.02, and 0.149 % on the flow), so there
// `e_ref = e1` and the allowance is `1.25 |e|`. The swirl's angular momentum is −2.15, +0.03,
// −0.05 % on grids 1, 2 and 4: grid 1 is not in the asymptotic range, so it runs on grid 2 with
// the other two, order 2 assumed (the lattice's) and Roache's two-grid factor 3:
// `e_ref = e4 + (e4 − e2) / 3 = −0.071 %` → `0.071 + 3 · 0.097 = 0.36 %`.
const SLIPSTREAM_TOLERANCE: f64 = 0.0184;
const WAKE_TOLERANCE: f64 = 0.0046;
const MOMENTUM_TOLERANCE: f64 = 0.00031;
const DUCT_PRESSURE_TOLERANCE: f64 = 0.0015;
const DUCT_FLOW_TOLERANCE: f64 = 0.0019;
const SWIRL_TOLERANCE: f64 = 0.0036;

/// The layer value at physical position `x` of a field sampled at cell centres `(i + ½) / s`,
/// linear between the two layers around it.
fn at_position(cells_per_unit: usize, x: f64, layer: impl Fn(usize) -> f64) -> f64 {
    let f = x * cells_per_unit as f64 - 0.5;
    let i = f.floor();
    let w = f - i;
    let i = i as usize;
    if w == 0.0 { layer(i) } else { (1.0 - w) * layer(i) + w * layer(i + 1) }
}

/// The confined slipstream `(u_wake, u_disk)` of a disk with pressure jump `dp / ρ` in a duct
/// blocked by the share `b` of its section, in a free stream `u0` (Garrett and Cummins, *J. Fluid
/// Mech.* 588:243–251, 2007, §2): the bypass speed `u2` solves
/// `(u0² − u2²)/2 + b dp = a1 · 2 dp` with the wake's share `a1 = (u0 − u2)/(u1 − u2)` and
/// `u1 = √(u2² + 2 dp)`; the disk's speed is `u1 a1 / b`.
fn confined_slipstream(u0: f64, dp: f64, b: f64) -> (f64, f64) {
    let residual = |u2: f64| {
        let u1 = (u2 * u2 + 2.0 * dp).sqrt();
        0.5 * (u0 * u0 - u2 * u2) + b * dp - (u0 - u2) / (u1 - u2) * 2.0 * dp
    };
    let (mut lo, mut hi) = (0.0, u0);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if residual(lo) * residual(mid) <= 0.0 { hi = mid } else { lo = mid }
    }
    let u2 = 0.5 * (lo + hi);
    let u1 = (u2 * u2 + 2.0 * dp).sqrt();
    (u1, u1 * (u0 - u2) / (u1 - u2) / b)
}

/// The slipstream's axial speed on its axis `x` downstream of the disk, from the free stream `u0`
/// to the far wake `u1`: the axis of a semi-infinite vortex cylinder of the wake's radius
/// `r_w = √(A u_disk / (π u1))` induces `(1 + x / √(x² + r_w²)) / 2` of the far-wake change (J. T.
/// Conway, *J. Fluid Mech.* 297:327–355, 1995; Burton et al., *Wind Energy Handbook*, 2001, ch. 3).
fn wake_on_axis(u0: f64, u1: f64, u_disk: f64, disk_area: f64, x: f64) -> f64 {
    let r_w2 = disk_area * u_disk / (std::f64::consts::PI * u1);
    u0 + (u1 - u0) * 0.5 * (1.0 + x / (x * x + r_w2).sqrt())
}

/// A 1D plug-flow channel (periodic across y and z) where the actuator disk covers the entire
/// cross-section (`radius` larger than the diagonal): every collision operator must recover the
/// exact pressure jump `Δp = T / A_eff` and conserve mass to round-off.
#[test]
fn full_channel_disk_recovers_exact_pressure_jump_across_collisions() {
    let (nx, ny, nz) = (32.0, 4.0, 4.0);
    let area = ny * nz;
    let thrust = 0.016; // Δp = 0.001 in lattice units (well in low-Mach regime)
    let u_in = 0.02;

    for collision in COLLISIONS {
        let mut d = domain([0.0; 3], [nx, ny, nz], 1.0);
        d.faces.x_min = FaceCondition::Velocity { velocity: [u_in, 0.0, 0.0], profile: Profile::Uniform };
        d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Characteristic, sigma: Some(0.25) };
        for f in [&mut d.faces.y_min, &mut d.faces.y_max, &mut d.faces.z_min, &mut d.faces.z_max] {
            *f = FaceCondition::Periodic {};
        }
        d.actuator_disks = vec![ActuatorDisk {
            name: "Rotor".into(),
            center: [15.0, 2.0, 2.0],
            axis: [1.0, 0.0, 0.0],
            radius: 4.0, // covers the full 4x4 cross-section
            hub_radius: 0.0,
            thickness: 2.0,
            thrust,
            torque: 0.0,
        }];
        let m = model(1.0, NU, d, collide(4000.0, 1.0, None, collision));
        let (setup, mut flow) = prepare(&m, &[]);
        assert!(flow.has_actuator_disks());
        assert_eq!(flow.zone_cells()[0].len(), 32); // 2 layers * 4 * 4
        run_all(&setup, &mut flow);

        let sample = flow.zone_samples()[0];
        let expected_dp = thrust / area;
        assert!((sample.fan_rise - expected_dp).abs() < ROUND_OFF * expected_dp, "{collision:?}: imposed rise {} vs {expected_dp}", sample.fan_rise);
        assert!(
            (sample.pressure - expected_dp).abs() < DUCT_PRESSURE_TOLERANCE * expected_dp,
            "{collision:?}: measured Δp {} vs exact {expected_dp}",
            sample.pressure
        );
        let expected_q = u_in * area;
        assert!((sample.flow - expected_q).abs() < DUCT_FLOW_TOLERANCE * expected_q, "{collision:?}: flow {} vs {expected_q}", sample.flow);

        // Global control-volume momentum balance:
        // Σ_out (ρ u_x² + p) - Σ_in (ρ u_x² + p) == T (no wall shear on periodic sides).
        let plane_momentum = |i: usize| -> f64 {
            let mut sum = 0.0;
            for k in 0..4 {
                for j in 0..4 {
                    if let Some((rho, u)) = flow.moments(setup.grid.index([i, j, k])) {
                        let p = (rho - 1.0) / 3.0;
                        sum += rho * u[0] * u[0] + p;
                    }
                }
            }
            sum
        };
        let net_force = plane_momentum(26) - plane_momentum(4);
        assert!((net_force - thrust).abs() < ROUND_OFF * thrust, "{collision:?}: global momentum flux {net_force} vs thrust {thrust}");
    }
}

/// Slipstream acceleration of a disk in a slip-walled open duct with uniform free-stream
/// velocity inlet and pressure outlet against the confined momentum theory: the disk's mean
/// speed and the wake's, and the global axial momentum balance.
#[test]
fn rankine_froude_slipstream_and_momentum_balance() {
    let (nx, ny, nz) = (56.0, 28.0, 28.0);
    let u_inf = 0.04;
    let radius = 4.5;
    let thickness = 2.0;
    let mut d = domain([0.0; 3], [nx, ny, nz], 1.0);
    d.initial_velocity = [u_inf, 0.0, 0.0];
    d.faces.x_min = FaceCondition::Velocity { velocity: [u_inf, 0.0, 0.0], profile: Profile::Uniform };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Characteristic, sigma: Some(0.25) };
    for f in [&mut d.faces.y_min, &mut d.faces.y_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = FaceCondition::Slip {};
    }
    // T = Δp A_eff with Δp = 0.0012 and the 4.5-cell disk's A_eff = 120 cells / 2 layers = 60.
    let thrust = 0.072;
    d.actuator_disks = vec![ActuatorDisk {
        name: "Prop".into(),
        center: [18.0, 14.0, 14.0],
        axis: [1.0, 0.0, 0.0],
        radius,
        hub_radius: 0.0,
        thickness,
        thrust,
        torque: 0.0,
    }];
    let m = model(1.0, 0.005, d, collide(2000.0, 1.0, None, Collision::Regularized));
    let (setup, mut flow) = prepare(&m, &[]);
    run_all(&setup, &mut flow);

    let sample = flow.zone_samples()[0];
    let n_cells = flow.zone_cells()[0].len() as f64;
    let a_eff = n_cells / thickness;
    let dp_exact = thrust / a_eff;
    let (u_wake_theory, u_disk_theory) = confined_slipstream(u_inf, dp_exact, a_eff / (ny * nz));

    // Disk mean axial velocity from reported volume flow / A_eff.
    let u_disk = sample.flow / a_eff;
    assert!(
        (u_disk - u_disk_theory).abs() < SLIPSTREAM_TOLERANCE * u_disk_theory,
        "disk velocity {u_disk:.5} vs confined momentum theory {u_disk_theory:.5}"
    );

    // Centreline wake velocity about one diameter past the disk, where the vortex cylinder of the
    // contracted wake has induced the share `wake_on_axis` gives of the far wake's change.
    let mut wake_u = 0.0;
    for j in 13..=14 {
        for k in 13..=14 {
            wake_u += flow.moments(setup.grid.index([27, j, k])).map_or(0.0, |(_, u)| u[0]);
        }
    }
    wake_u /= 4.0;
    let wake_theory = wake_on_axis(u_inf, u_wake_theory, u_disk_theory, a_eff, 27.5 - 18.0);
    assert!(
        (wake_u - wake_theory).abs() < WAKE_TOLERANCE * wake_theory,
        "wake velocity {wake_u:.5} vs confined momentum theory with the wake's induction {wake_theory:.5}"
    );

    // The static pressure rises across the disk (its exact jump `T / A` is the uniform duct's check:
    // here the stream accelerates across the disk's thickness and the total pressure decays by
    // viscosity along the wake, so no grid-converged reference exists for the jump).
    assert!(sample.pressure > 0.0, "static pressure must rise across the disk: {}", sample.pressure);

    // Global axial momentum conservation over slip-walled control volume x = 4..48.
    let plane_momentum = |i: usize| -> f64 {
        let mut sum = 0.0;
        for k in 0..28 {
            for j in 0..28 {
                if let Some((rho, u)) = flow.moments(setup.grid.index([i, j, k])) {
                    sum += rho * u[0] * u[0] + (rho - 1.0) / 3.0;
                }
            }
        }
        sum
    };
    let net_thrust = plane_momentum(48) - plane_momentum(4);
    assert!((net_thrust - thrust).abs() < MOMENTUM_TOLERANCE * thrust, "global axial momentum balance {net_thrust:.6} vs applied thrust {thrust:.6}");
}

/// Swirl torque imparts right-hand tangential velocity downstream of the disk and conserves
/// angular momentum flux across the disk (`∫ ρ u_x r u_θ dA ≈ Q`), on a grid of two cells per unit
/// length (where the allowance of [`SWIRL_TOLERANCE`] holds).
#[test]
fn swirl_torque_imparts_right_hand_rotation_and_conserves_angular_momentum() {
    const CELLS_PER_UNIT: usize = 2;
    let h = 1.0 / CELLS_PER_UNIT as f64;
    let u_in = 0.03;
    let torque = 0.08;
    let mut d = domain([0.0; 3], [32.0, 16.0, 16.0], h);
    d.initial_velocity = [u_in, 0.0, 0.0];
    d.faces.x_min = FaceCondition::Velocity { velocity: [u_in, 0.0, 0.0], profile: Profile::Uniform };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Convective, sigma: None };
    for f in [&mut d.faces.y_min, &mut d.faces.y_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = FaceCondition::Slip {};
    }
    d.actuator_disks = vec![ActuatorDisk {
        name: "Swirl".into(),
        center: [12.0, 8.0, 8.0],
        axis: [1.0, 0.0, 0.0],
        radius: 4.5,
        hub_radius: 1.0,
        thickness: 2.0,
        thrust: 0.0,
        torque,
    }];
    let m = model(1.0, 0.005, d, collide(1500.0, h, None, Collision::Regularized));
    let (setup, mut flow) = prepare(&m, &[]);
    // The hub cutout (radius 1) excludes the cell whose centre is 0.35 from the axis.
    let hub_cell = setup.grid.index([23, 16, 16]) as u32;
    assert!(!flow.zone_cells()[0].contains(&hub_cell), "hub cutout should exclude centre cells");
    run_all(&setup, &mut flow);

    // The flux through the plane at `x`, in physical units (a cell's area is `h²`).
    let angular_momentum_flux = |x: f64| -> f64 {
        at_position(CELLS_PER_UNIT, x, |i| {
            let mut flux = 0.0;
            for k in 0..16 * CELLS_PER_UNIT {
                for j in 0..16 * CELLS_PER_UNIT {
                    if let Some((rho, u)) = flow.moments(setup.grid.index([i, j, k])) {
                        let dy = (j as f64 + 0.5) * h - 8.0;
                        let dz = (k as f64 + 0.5) * h - 8.0;
                        // (r × u)_x = y u_z - z u_y (right-hand rule about +x)
                        flux += rho * u[0] * (dy * u[2] - dz * u[1]) * h * h;
                    }
                }
            }
            flux
        })
    };
    let am_up = angular_momentum_flux(4.5);
    let am_down = angular_momentum_flux(14.5);
    assert!(am_up.abs() < SWIRL_TOLERANCE * torque, "upstream angular momentum should be near zero: {am_up}");
    assert!((am_down - torque).abs() < SWIRL_TOLERANCE * torque, "downstream angular momentum flux {am_down:.5} vs applied torque {torque:.5}");
}

/// A swirl torque on cells that are not symmetric about the disk's centre (it sits off the lattice
/// here) is a pure couple: the force summed over the disk's cells vanishes to round-off.
#[test]
fn swirl_on_an_off_lattice_disk_applies_no_net_side_force() {
    // The sum of `n` terms of magnitude `m` is exact to about `n · m` times the double's epsilon.
    const ROUND_OFF: f64 = 1e-12;
    let mut d = domain([0.0; 3], [24.0, 12.0, 12.0], 1.0);
    d.faces.x_min = FaceCondition::Velocity { velocity: [0.02, 0.0, 0.0], profile: Profile::Uniform };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
    d.actuator_disks = vec![ActuatorDisk {
        name: "Swirl".into(),
        center: [10.0, 6.3, 5.8],
        axis: [1.0, 0.0, 0.0],
        radius: 3.0,
        hub_radius: 0.0,
        thickness: 2.0,
        thrust: 0.0,
        torque: 0.01,
    }];
    let m = model(1.0, NU, d, step(10.0, 1.0, None));
    let (_, flow) = prepare(&m, &[]);
    let (total, magnitude) = flow.zone_push_total(0);
    assert!(magnitude > 0.0, "the swirl pushes its cells");
    let net = (total[0] * total[0] + total[1] * total[1] + total[2] * total[2]).sqrt();
    assert!(net < ROUND_OFF * magnitude, "net force {net:e} against the cells' {magnitude:e}");
}

/// A disk whose downstream layer is all obstacle has no pressure to read there: the measured rise
/// is NaN (not measured), not a value made up from a default density.
#[test]
fn a_disk_with_no_fluid_to_read_downstream_reports_no_measured_pressure() {
    let mut d = domain([0.0; 3], [24.0, 12.0, 12.0], 1.0);
    d.faces.x_min = FaceCondition::Velocity { velocity: [0.02, 0.0, 0.0], profile: Profile::Uniform };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
    d.obstacles = vec!["Wall".into()];
    d.actuator_disks = vec![ActuatorDisk {
        name: "Rotor".into(),
        center: [10.0, 6.0, 6.0],
        axis: [1.0, 0.0, 0.0],
        radius: 3.0,
        hub_radius: 0.0,
        thickness: 2.0,
        thrust: 0.01,
        torque: 0.0,
    }];
    let m = model(1.0, NU, d, step(10.0, 1.0, None));
    let wall = [obstacle("Wall", cuboid([11.0, -1.0, -1.0], [12.0, 13.0, 13.0]), &CUBOID_FACES)];
    let (_, flow) = prepare(&m, &wall);
    let sample = flow.zone_samples()[0];
    assert!(sample.pressure.is_nan(), "{}", sample.pressure);
    assert!(sample.fan_rise > 0.0, "the imposed rise is still reported");
}

/// Negative thrust (braking / turbine mode), tilted axis, and `solve_fluid` zone reporting.
#[test]
fn negative_thrust_and_tilted_axis_solve_cleanly() {
    let mut d = domain([0.0; 3], [24.0, 12.0, 12.0], 1.0);
    d.initial_velocity = [0.03, 0.0, 0.0];
    d.faces.x_min = FaceCondition::Velocity { velocity: [0.03, 0.0, 0.0], profile: Profile::Uniform };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Convective, sigma: None };
    for f in [&mut d.faces.y_min, &mut d.faces.y_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = FaceCondition::Slip {};
    }
    d.actuator_disks = vec![ActuatorDisk {
        name: "Brake".into(),
        center: [12.0, 6.0, 6.0],
        axis: [1.0, 0.2, 0.0],
        radius: 3.0,
        hub_radius: 0.0,
        thickness: 2.0,
        thrust: -0.02,
        torque: 0.0,
    }];
    let m = model(1.0, NU, d, step(400.0, 1.0, None));
    let res = solve_fluid(&m, None, &[], &Limits::default()).unwrap();
    assert_eq!(res.zones.len(), 1);
    assert!(res.zones[0].actuator_disk);
    assert!(!res.zones[0].fan);
    assert!(*res.zones[0].fan_rise.last().unwrap() < 0.0, "negative thrust gives negative imposed Δp");
    assert!(*res.zones[0].pressure.last().unwrap() < 0.0, "negative thrust drops static pressure");
}

/// Hostile / invalid actuator-disk placements and GPU backend refusal must return structured
/// errors, never panic.
#[test]
fn hostile_actuator_disks_and_gpu_refusal_return_errors() {
    let base = || {
        let mut d = domain([0.0; 3], [12.0, 6.0, 6.0], 1.0);
        d.faces.x_min = FaceCondition::Velocity { velocity: [0.01, 0.0, 0.0], profile: Profile::Uniform };
        d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: Outflow::Uniform, sigma: None };
        d
    };
    let good = || ActuatorDisk {
        name: "Disk".into(),
        center: [6.0, 3.0, 3.0],
        axis: [1.0, 0.0, 0.0],
        radius: 2.0,
        hub_radius: 0.0,
        thickness: 2.0,
        thrust: 0.005,
        torque: 0.0,
    };

    for bad in [
        // Outside domain
        ActuatorDisk { center: [50.0, 3.0, 3.0], ..good() },
        // Too thin / between cell centres
        ActuatorDisk { center: [6.0, 3.0, 3.0], thickness: 0.1, ..good() },
        // Overlaps inlet layer (x = 0.5)
        ActuatorDisk { center: [1.0, 3.0, 3.0], thickness: 2.0, ..good() },
        // Overlaps outlet layer (x = 11.5)
        ActuatorDisk { center: [11.0, 3.0, 3.0], thickness: 2.0, ..good() },
        // Excessive lattice force (> MAX_LATTICE_ACCELERATION = 0.01 per cell)
        ActuatorDisk { thrust: 50.0, ..good() },
        // Torque on a single centreline cell (zero polar moment)
        ActuatorDisk { center: [6.5, 3.5, 3.5], radius: 0.2, thickness: 0.2, thrust: 0.0, torque: 0.01, ..good() },
    ] {
        let mut d = base();
        d.actuator_disks = vec![bad.clone()];
        let m = model(1.0, NU, d, step(10.0, 1.0, None));
        let made = Setup::new(&m, None, &[], &Limits::default()).and_then(|s| Flow::new(&s, &[]));
        assert!(made.is_err(), "{bad:?} should have been refused");
    }

    // GPU backend refuses actuator disks cleanly before opening any device.
    let mut d = base();
    d.actuator_disks = vec![good()];
    let m = model(1.0, NU, d, step(10.0, 1.0, None));
    let err = solve_fluid_on(&m, None, &[], &Limits::default(), Choice::Device).unwrap_err().to_string();
    assert!(err.contains("actuator disks"), "{err}");
    assert!(err.contains("cpu"), "{err}");
}
