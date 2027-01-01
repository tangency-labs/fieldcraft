//! The force-driven Musker channel (#938). During start-up the walls do not carry the whole
//! drive. Measure the momentum exchanged instead of assigning u_τ = √(aδ) to a transient.
//! Lee & Moser, JFM 774:395–415 (2015), doi:10.1017/jfm.2015.268, supply the nominal bulk speeds.
//! Compare start-up (2 + 2 blocks, as in `matched_channel.rs`) with a fixed 40 + 80 window.
//! Test the statistical evidence for speed and stress separately, never stop on agreement with DNS.

use super::*;
use fieldcraft_lbm::Limits;
use std::f64::consts::PI;

const GRID: &str = "FIELDCRAFT_MUSKER_CHANNEL_GPU";
const PER_BLOCK: usize = 32;

#[derive(Clone, Copy)]
struct Sampling {
    discard: usize,
    keep: usize,
}

const STARTUP: Sampling = Sampling { discard: 2 * PER_BLOCK, keep: 2 * PER_BLOCK };
const LONG: Sampling = Sampling { discard: 40 * PER_BLOCK, keep: 80 * PER_BLOCK };

/// Both y walls of the periodic channel. As in `solve.fluid`, average the last two lattice steps
/// of each sample (Ladd, JFM 271, 1994), not two read-backs a sampling interval apart.
fn wall_shear(setup: &Setup, flow: &mut dyn Backend, stride: u64) -> f64 {
    let [nx, _, nz] = setup.grid.cells;
    let area = 2.0 * (nx * nz) as f64 * setup.grid.spacing.powi(2);
    let drag = |f: &[[f64; 3]]| f[BoxFace::YMin.index()][0] + f[BoxFace::YMax.index()][0];
    assert!(stride >= 2);
    flow.advance(stride - 1).unwrap();
    let first = drag(&flow.forces().unwrap());
    flow.advance(1).unwrap();
    0.5 * (first + drag(&flow.forces().unwrap())) * setup.force_scale() / area
}

struct Window {
    bulk: Blocks,
    shear: Blocks,
    /// Mean streamwise velocity at each cell centre, in model units.
    rows: Vec<f64>,
    max_mach: f64,
    density_departure: f64,
}

impl Window {
    /// Fold the halves before interpolating in measured wall units. A requested point nearer
    /// the wall than the first cell (or past the last centre) has no two samples bracketing it.
    fn u_plus(&self, setup: &Setup, u_tau: f64, y_plus: f64) -> Option<f64> {
        let n = self.rows.len() / 2;
        let j = y_plus * setup.viscosity / (setup.grid.spacing * u_tau) - 0.5;
        if !(0.0..=(n - 1) as f64).contains(&j) {
            return None;
        }
        let mean = |i: usize| 0.5 * (self.rows[i] + self.rows[2 * n - 1 - i]) / u_tau;
        let i = j.floor() as usize;
        let a = mean(i);
        Some(a + (mean((i + 1).min(n - 1)) - a) * (j - i as f64))
    }
}

/// All cells are fluid, including the first row at Δx/2. Its reported velocity is the one
/// imposed by the reconstruction. It is not a stored population momentum.
fn sample(setup: &Setup, flow: &mut dyn Backend, stride: u64, Sampling { discard, keep }: Sampling) -> Window {
    let [nx, ny, nz] = setup.grid.cells;
    assert_eq!(flow.fluid_cells(), nx * ny * nz);
    let mut bulk = Blocks::new(PER_BLOCK, discard as u64).unwrap();
    let mut shear = Blocks::new(PER_BLOCK, discard as u64).unwrap();
    let mut rows = vec![0.0; ny];
    let mut sums = vec![0.0; ny];
    let scale = setup.velocity_scale() / (nx * nz) as f64;
    let (mut max_sq, mut density_departure) = (0.0_f64, 0.0_f64);
    for k in 0..=discard + keep {
        if k > 0 {
            shear.push(wall_shear(setup, flow, stride)).unwrap();
        }
        let fields = flow.fields().unwrap();
        sums.fill(0.0);
        for plane in fields.velocity.chunks_exact(nx * ny) {
            for (sum, line) in sums.iter_mut().zip(plane.chunks_exact(nx)) {
                for &[u, v, w] in line {
                    *sum += u;
                    let speed_sq = u * u + v * v + w * w;
                    assert!(speed_sq.is_finite());
                    max_sq = max_sq.max(speed_sq);
                }
            }
        }
        for rho in fields.density {
            assert!(rho.is_finite() && rho > 0.0);
            density_departure = density_departure.max((rho - 1.0).abs());
        }
        if k > 0 {
            bulk.push(sums.iter().sum::<f64>() * scale / ny as f64).unwrap();
        }
        if k > discard {
            for (mean, sum) in rows.iter_mut().zip(&sums) {
                *mean += sum * scale / keep as f64;
            }
        }
    }
    Window { bulk, shear, rows, max_mach: (3.0 * max_sq).sqrt(), density_departure }
}

fn periodic_channel(n: usize, nx: usize, nz: usize, dx: f64, acceleration: f64) -> FluidDomain {
    let mut d = domain([0.0; 3], [nx as f64 * dx, 2.0 * n as f64 * dx, nz as f64 * dx], dx);
    for f in [&mut d.faces.x_min, &mut d.faces.x_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = PERIODIC;
    }
    d.acceleration = [acceleration, 0.0, 0.0];
    d
}

/// The same blunt profile with three-dimensional perturbations as `matched_channel.rs`,
/// centred at y = δ = 1 for a halfway wall, not at 1 + Δx/2 as for an on-node wall.
fn channel(lm: &LeeMoser, n: usize, mach: f64, sampling: Sampling) -> (Setup, Flow, u64) {
    let dx = 1.0 / n as f64;
    let (nx, nz) = ((2.0 * PI / dx).round() as usize, (PI / dx).round() as usize);
    let mut d = periodic_channel(n, nx, nz, dx, 1.0);
    d.initial_velocity = [lm.bulk, 0.0, 0.0];
    let dt = mach * dx / (3f64.sqrt() * lm.bulk);
    let stride = (1.0 / (PER_BLOCK as f64 * dt)).round() as u64;
    let steps = stride * (sampling.discard + sampling.keep) as u64;
    let mut p = wall_modelled(collide(steps as f64 * dt, dt, None, Collision::Hrr), 0.1);
    if let Procedure::Fluid { sigma, end_time, steps: count, .. } = &mut p {
        *sigma = Some(HrrSigma::Value(0.99));
        (*end_time, *count) = (None, Some(steps));
    }
    let m = model(1.0, 1.0 / lm.re_tau, d, p);
    let limits = Limits { max_cell_updates: (nx * 2 * n * nz) as u64 * steps, ..Limits::default() };
    let setup = Setup::new(&m, None, &[], &limits).unwrap();
    let mut flow = Flow::new(&setup, &[]).unwrap();
    channel_start::seed(&mut flow, &setup, lm.bulk, 0.0);
    (setup, flow, stride)
}

#[test]
#[ignore = "heavy: set FIELDCRAFT_MUSKER_CHANNEL_GPU to 13, 15, 30 or 33 (docs/verification.md, #938)"]
fn musker_startup_at_two_mach_numbers() {
    run_musker(STARTUP);
}

#[test]
#[ignore = "hours on fine grids: set FIELDCRAFT_MUSKER_CHANNEL_GPU as for the start-up run (#938)"]
fn nightly_musker_fixed_window_at_two_mach_numbers() {
    run_musker(LONG);
}

fn run_musker(sampling: Sampling) {
    let Ok(value) = std::env::var(GRID) else {
        println!("set {GRID} to select a Musker channel grid");
        return;
    };
    // A single grid can take hours. An interrupted second case need not repeat the first.
    let (grid, machs): (&str, &[f64]) = match value.split_once(':') {
        None => (&value, &[0.09, 0.10]),
        Some((grid, "0.09")) => (grid, &[0.09]),
        Some((grid, "0.1" | "0.10")) => (grid, &[0.10]),
        Some(_) => panic!("expected {GRID}=N or N:Mach with Mach 0.09 or 0.10"),
    };
    let (n, lm) = match grid.parse::<usize>() {
        Ok(n @ (13 | 15)) => (n, lm_950()),
        Ok(n @ (30 | 33)) => (n, LM_2000),
        _ => panic!("expected 13, 15, 30 or 33 cells per half-height in {GRID}"),
    };
    for &mach in machs {
        let (setup, flow, stride) = channel(&lm, n, mach, sampling);
        let updates = setup.grid.len() as u64 * setup.steps;
        println!("N {n}, nominal Mach {mach}: {} steps, {updates} cell updates", setup.steps);
        let Some(mut device) = gpu(&flow, Streaming::InPlace) else { return };
        drop(flow);
        let w = sample(&setup, &mut *device, stride, sampling);
        let ub = w.bulk.mean();
        let shear = w.shear.mean();
        let u_tau = (shear / setup.density).sqrt();
        let cf = 2.0 * (u_tau / ub).powi(2);
        let start = sampling.discard as f64 * stride as f64 * setup.time_step;
        let end = setup.steps as f64 * setup.time_step;
        println!(
            "Re_τ {}, N {n}, nominal Mach {mach}, τ⁺ {:.8}, t {start:.5}–{end:.5}: peak sampled Mach {:.5}, max |ρ/ρ₀ − 1| {:.5}",
            lm.re_tau, setup.tau_plus, w.max_mach, w.density_departure
        );
        assert!(u_tau.is_finite() && u_tau > 0.0 && ub > 0.0);
        let profile = [30.0, 100.0, 300.0].map(|y| w.u_plus(&setup, u_tau, y));
        println!("U_b {ub:.6}, wall stress {shear:.6}, u_τ {u_tau:.6}, C_f {cf:.7} (nominal Lee & Moser {:.7})", 2.0 / lm.bulk.powi(2));
        println!("U⁺ at y⁺ 30/100/300: {profile:?}");
        for (name, stream) in [("U_b", w.bulk), ("wall stress", w.shear)] {
            if stream.means().len() < fieldcraft_lbm::statistics::MIN_BLOCKS {
                println!("{name} blocks {:?}: inconclusive", stream.means());
            } else {
                println!("{name} sampling: {:?}", stream.acceptance());
            }
        }
    }
}

/// Start a laminar plane channel from rest. Initially momentum goes into the fluid too;
/// the two-step force must match the impulse budget, not the steady drive.
#[test]
fn starting_wall_shear_accounts_for_the_change_in_stored_momentum() {
    let dx = 1.0 / 16.0;
    let d = periodic_channel(8, 2, 3, dx, 0.1);
    let m = model(1.2, 1.0 / 6.0, d, step(1.0, dx * dx, Some(3.0 / 16.0)));
    let (setup, mut flow) = prepare(&m, &[]);
    let before = wall_balance::population_momentum(&flow);
    let mass = flow.mass();
    let drive = flow.acceleration().map(|a| 2.0 * a * mass);
    let shear = wall_shear(&setup, &mut flow, 2);
    let after = wall_balance::population_momentum(&flow);
    // Both walls have six cells. The normal forces cancel and there is no wall-law request.
    // Use the shared budget's mass-scaled round-off floor for the sums at rest.
    let area = 2.0 * 6.0;
    let impulse = [2.0 * shear * area * dx * dx / setup.force_scale(), 0.0, 0.0];
    let budget = wall_balance::closed_step(before, after, drive, impulse, [0.0; 3], area, mass, 1e-12, f64::EPSILON).unwrap();
    assert!(budget.budget_ok, "{budget:?}");
}

/// Poiseuille at height 1, TRT Λ = 3/16: u = 4 U y(1−y) at cell centres. Its midpoint
/// mean is U (2/3 + 1/(3 ny²)); linear interpolation at a row boundary loses U/ny².
/// After two diffusion times the slowest transient has decayed by exp(−2π²) < 3e-9.
#[test]
fn the_window_recovers_poiseuille_shear_bulk_and_wall_units() {
    let (ny, rho, nu, peak) = (16, 1.2, 1.0 / 6.0, 0.1);
    let dx = 1.0 / ny as f64;
    let dt = dx * dx;
    for sampling in [STARTUP, LONG] {
        // Discard at least two diffusion times even when the retained window is twice as long.
        let stride = (2.0 / (nu * dt * sampling.discard as f64)).ceil() as u64;
        let end = (sampling.discard + sampling.keep) as f64 * stride as f64 * dt;
        let d = periodic_channel(ny / 2, 2, 3, dx, 8.0 * nu * peak);
        let m = model(rho, nu, d, step(end, dt, Some(3.0 / 16.0)));
        let (setup, mut flow) = prepare(&m, &[]);
        let w = sample(&setup, &mut flow, stride, sampling);
        let u_tau = (4.0 * nu * peak).sqrt();
        assert!((w.shear.mean() / (rho * u_tau * u_tau) - 1.0).abs() < 1e-8);
        assert!((w.bulk.mean() / peak - (2.0 + dx * dx) / 3.0).abs() < 1e-8);
        let u = w.u_plus(&setup, u_tau, 0.25 * u_tau / nu).unwrap();
        assert!((u * u_tau / peak - (0.75 - dx * dx)).abs() < 1e-8);
        assert_eq!(w.u_plus(&setup, u_tau, 0.25 * dx * u_tau / nu), None);
    }
}

/// What the device does not do with the Musker wall is refused before a device is asked for.
#[test]
fn the_musker_walls_cpu_only_modes_are_refused() {
    let mut d = domain([0.0; 3], [1.0, 2.0, 1.0], 0.25);
    for f in [&mut d.faces.x_min, &mut d.faces.x_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = FaceCondition::Periodic {};
    }
    let mut p = collide(1.0, 0.01, None, Collision::Regularized);
    if let Procedure::Fluid { turbulence, .. } = &mut p {
        *turbulence =
            Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: Some(fieldcraft_model::WallModel::Musker) });
    }
    let (_, flow) = prepare(&model(1.0, 1e-3, d, p), &[]);
    let refusal = |flow: &Flow| GpuFlow::new(flow, Policy::Auto).err().map(|e| e.to_string()).unwrap_or_default();
    let mut held = flow.clone();
    held.hold_eddy_viscosity(vec![0.0; held.grid().len()]).unwrap();
    assert!(refusal(&held).contains("eddy viscosity held"), "{}", refusal(&held));
    let mut linked = flow;
    linked.set_musker_first_link(true).unwrap();
    assert!(refusal(&linked).contains("first link"), "{}", refusal(&linked));
}
