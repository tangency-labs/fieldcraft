//! Configurable matching/sampling height for the Musker wall model (`crates/lbm/src/wall.rs`,
//! `crates/lbm/src/flow.rs`) and live CPU channel study (#938).
//!
//! Malaspinas & Sagaut (J. Comput. Phys. 275:25–40, 2014, doi:10.1016/j.jcp.2014.06.020) sample
//! at the second cell off the wall (`sample_row = 2`, `y_sample = 3 y₁ = 1.5 Δx`). Kawai & Larsson
//! (Phys. Fluids 24:015105, 2012, doi:10.1063/1.3678331) show that sampling farther from the wall
//! avoids under-resolved near-wall stress. These tests check that changing `sample_row`:
//! - leaves the default (`sample_row = 2`) bit-for-bit identical to unmodified `Flow::new`;
//! - walks `sample_row - 1` steps along the inward normal, evaluates `wall_law` at
//!   `y_sample = (2 * sample_row - 1) * y₁`, closes the per-step momentum budget, and changes the
//!   carried wall shear;
//! - refuses hostile row indices and non-Musker flows without panicking, and falls back cleanly to
//!   bounce-back when the sampling path leaves the box or meets a solid cell;
//! - stays bit-for-bit deterministic across thread counts;
//! - reproduces the PR #1558 channel study protocol on CPU across sampling rows 1, 2, 3.

mod common;
#[path = "support/wall_balance.rs"]
mod wall_balance;

use std::f64::consts::PI;

use common::*;
use fieldcraft_lbm::backend::Backend;
use fieldcraft_lbm::lattice::{C, Q};
use fieldcraft_lbm::statistics::Blocks;
use fieldcraft_lbm::wall::wall_law;
use fieldcraft_lbm::{Flow, Limits, Setup};
use fieldcraft_model::{BoxFace, Collision, FluidDomain, HrrSigma, Procedure, Turbulence, WallModel};

const PERIODIC: FaceCondition = FaceCondition::Periodic {};
use fieldcraft_model::FaceCondition;

fn musker_procedure(steps: u64, dt: f64, c: f64) -> Procedure {
    let mut p = collide(steps as f64 * dt, dt, None, Collision::Hrr);
    if let Procedure::Fluid { turbulence, sigma, end_time, steps: count, .. } = &mut p {
        *turbulence = Some(Turbulence::Smagorinsky { constant: c, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::Musker) });
        *sigma = Some(HrrSigma::Value(0.99));
        (*end_time, *count) = (None, Some(steps));
    }
    p
}

fn periodic_channel(n: usize, nx: usize, nz: usize, dx: f64, acceleration: f64) -> FluidDomain {
    let mut d = domain([0.0; 3], [nx as f64 * dx, 2.0 * n as f64 * dx, nz as f64 * dx], dx);
    for f in [&mut d.faces.x_min, &mut d.faces.x_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = PERIODIC;
    }
    d.acceleration = [acceleration, 0.0, 0.0];
    d
}

fn seed_perturbed_channel(flow: &mut Flow, setup: &Setup, bulk: f64) {
    let grid = *flow.grid();
    let [nx, _, nz] = grid.cells;
    let (kx, kz) = (2.0 * PI / (nx as f64 * grid.spacing), 2.0 * PI / (nz as f64 * grid.spacing));
    let to_lattice = 1.0 / setup.velocity_scale();
    flow.set_equilibrium(|cell| {
        let [x, y, z] = grid.centre(cell);
        let eta = y - 1.0;
        let wall = (1.0 - eta * eta).max(0.0);
        // Use libm so the initial field's bits do not depend on the platform.
        let u = 1.15 * bulk * (1.0 - libm::pow(eta.abs().min(1.0), 8.0)) + 2.0 * libm::sin(2.0 * kz * z) * libm::cos(kx * x) * wall;
        let v = 1.5 * wall * libm::cos(2.0 * kz * z) * libm::sin(3.0 * kx * x);
        let w = 1.5 * wall * eta * libm::sin(kx * x) * libm::cos(kz * z);
        (1.0, [u * to_lattice, v * to_lattice, w * to_lattice])
    });
}

fn coarse_musker_channel(steps: u64) -> (Setup, Flow) {
    let (n, re_tau, ub) = (6usize, 180.0, 15.7);
    let dx = 1.0 / n as f64;
    let (nx, nz) = ((2.0 * PI / dx).round() as usize, (PI / dx).round() as usize);
    let mut d = periodic_channel(n, nx, nz, dx, 1.0);
    d.initial_velocity = [ub, 0.0, 0.0];
    let dt = 0.1 * dx / ub;
    let m = model(1.0, 1.0 / re_tau, d, musker_procedure(steps, dt, 0.1));
    let (setup, mut flow) = prepare(&m, &[]);
    seed_perturbed_channel(&mut flow, &setup, ub);
    (setup, flow)
}

fn populations_hash(flow: &Flow) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for cell in 0..flow.grid().len() {
        for q in 0..Q {
            h ^= flow.population(q, cell).to_bits();
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
    }
    h
}

#[test]
fn musker_default_sample_row_is_unchanged() {
    let (setup, mut unmodified) = coarse_musker_channel(20);
    assert_eq!(unmodified.musker_sample_row(), Some(2));
    run_all(&setup, &mut unmodified);

    let (setup2, mut explicit_two) = coarse_musker_channel(20);
    explicit_two.set_musker_sample_row(2).unwrap();
    assert_eq!(explicit_two.musker_sample_row(), Some(2));
    run_all(&setup2, &mut explicit_two);

    assert_eq!(populations_hash(&unmodified), populations_hash(&explicit_two));
    assert_eq!(unmodified.forces(), explicit_two.forces());
}

#[test]
fn musker_sample_row_follows_law_and_closes_budget() {
    let mut hashes = Vec::new();
    let mut shears = Vec::new();
    for sample_row in [1usize, 2, 3, 4] {
        let (setup, mut flow) = coarse_musker_channel(20);
        flow.set_musker_sample_row(sample_row).unwrap();
        assert_eq!(flow.musker_sample_row(), Some(sample_row));

        let grid = *flow.grid();
        let nu = (setup.tau_plus - 0.5) / 3.0;
        let a = flow.acceleration();
        let m0 = flow.mass();
        let mut p = wall_balance::population_momentum(&flow);
        let area = 2.0 * (grid.cells[0] * grid.cells[2]) as f64;
        let y_sample = (2 * sample_row - 1) as f64 * 0.5;

        // Verify each wall cell's sampling cell is (sample_row - 1) steps along its inward normal.
        let wall_info: Vec<(usize, usize, f64, [f64; 3], usize)> = flow
            .walls()
            .unwrap()
            .wall_cells()
            .map(|(cell, q, dist, v_wall, sample_cell)| {
                let sample = sample_cell.expect("N = 6 channel has room for rows 1..=4");
                let start = grid.coords(cell);
                let step = C[q];
                let expected = [0, 1, 2].map(|axis| (start[axis] as i64 + (sample_row - 1) as i64 * i64::from(step[axis])) as usize);
                assert_eq!(sample, grid.index(expected), "row {sample_row}, cell {cell}, link {q}");
                assert!((dist - 0.5).abs() < 1e-14);
                (cell, q, dist, v_wall, sample)
            })
            .collect();
        assert_eq!(wall_info.len(), 2 * grid.cells[0] * grid.cells[2]);

        let mut max_law_err = 0.0f64;
        let mut max_rate_err = 0.0f64;
        let mut max_mass_drift = 0.0f64;

        for _ in 0..setup.steps {
            let pre_u: Vec<[f64; 3]> = (0..grid.len()).map(|c| flow.moments(c).map_or([0.0; 3], |m| m.1)).collect();
            flow.step().unwrap();
            let next = wall_balance::population_momentum(&flow);
            let m = flow.mass();
            max_mass_drift = max_mass_drift.max((m / m0 - 1.0).abs());
            let wall: [f64; 3] = [0, 1, 2].map(|k| flow.forces().iter().map(|f| f[k]).sum());
            let requested = flow
                .walls()
                .unwrap()
                .wall_cells()
                .filter(|w| w.4.is_some())
                .map(|(cell, q, distance, _, _)| {
                    let target = flow.walls().unwrap().modelled(cell).unwrap().0;
                    let normal = C[q].map(|v| f64::from(v) * 0.5 / distance);
                    wall_balance::musker_request(target, normal, distance, nu).unwrap()
                })
                .fold([0.0; 3], |sum, r| [0, 1, 2].map(|k| sum[k] + r[k]));
            let report =
                wall_balance::closed_step(p, next, a.map(|v| v * m), wall, requested.map(|r| r / area), area, m, 1e-12, f64::EPSILON).unwrap();
            assert!(report.budget_ok, "row {sample_row}: {report:?}");

            // Check that Walls::sample evaluated wall_law at y_sample = (2 * sample_row - 1) * 0.5.
            let walls = flow.walls().unwrap();
            for &(cell, q, dist, v_wall, sample) in &wall_info {
                let u_sample = pre_u[sample];
                let normal = C[q].map(|v| f64::from(v) * 0.5 / dist);
                let rel = [0, 1, 2].map(|k| u_sample[k] - v_wall[k]);
                let un = rel[0] * normal[0] + rel[1] * normal[1] + rel[2] * normal[2];
                let t = [0, 1, 2].map(|k| rel[k] - un * normal[k]);
                let speed = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt();
                let (u1, nu_t) = wall_law(speed, dist, y_sample, nu);
                let scale = if speed > 0.0 && u1.is_finite() { u1 / speed } else { 0.0 };
                let want_u = [0, 1, 2].map(|k| v_wall[k] + scale * t[k]);
                let want_rate = 1.0 / (3.0 * (nu + nu_t) + 0.5);
                let (got_u, got_rate) = walls.modelled(cell).unwrap();
                for k in 0..3 {
                    max_law_err = max_law_err.max((got_u[k] - want_u[k]).abs());
                }
                max_rate_err = max_rate_err.max((got_rate - want_rate).abs() / want_rate);
            }
            p = next;
        }

        let total_wall_x: f64 = flow.forces().iter().map(|f| f[0]).sum();
        assert!(max_law_err < 1e-12, "row {sample_row} law error {max_law_err}");
        assert!(max_rate_err < 1e-12, "row {sample_row} rate error {max_rate_err}");
        assert!(max_mass_drift < 1e-3, "row {sample_row} mass drift {max_mass_drift}");
        hashes.push((sample_row, populations_hash(&flow)));
        shears.push((sample_row, total_wall_x));
    }

    for i in 0..hashes.len() {
        for j in (i + 1)..hashes.len() {
            assert_ne!(hashes[i].1, hashes[j].1, "rows {} and {} produced identical populations", hashes[i].0, hashes[j].0);
            assert!(
                (shears[i].1 - shears[j].1).abs() > 1e-9,
                "rows {} and {} produced indistinguishable wall shear: {} vs {}",
                shears[i].0,
                shears[j].0,
                shears[i].1,
                shears[j].1
            );
        }
    }
}

#[test]
fn musker_sample_row_hostile_and_blocked() {
    let (_, mut flow) = coarse_musker_channel(4);
    assert!(flow.set_musker_sample_row(0).is_err());
    assert_eq!(flow.musker_sample_row(), Some(2));
    assert!(flow.set_musker_sample_row(usize::MAX).is_err());
    assert_eq!(flow.musker_sample_row(), Some(2));

    // Non-Musker flows must refuse set_musker_sample_row and return None from musker_sample_row.
    let mut d = periodic_channel(4, 4, 4, 0.25, 1e-3);
    d.initial_velocity = [0.0, 0.0, 0.0];
    let laminar_model = model(1.0, 0.05, d.clone(), step(0.1, 0.025, None));
    let (_, mut laminar) = prepare(&laminar_model, &[]);
    assert_eq!(laminar.musker_sample_row(), None);
    assert!(laminar.set_musker_sample_row(2).is_err());

    let mut plain_smag = collide(0.1, 0.025, None, Collision::Hrr);
    if let Procedure::Fluid { turbulence, sigma, .. } = &mut plain_smag {
        *turbulence = Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: Some(26.0), wall_model: None });
        *sigma = Some(HrrSigma::Value(0.99));
    }
    let (_, mut damped) = prepare(&model(1.0, 0.05, d, plain_smag), &[]);
    assert_eq!(damped.musker_sample_row(), None);
    assert!(damped.set_musker_sample_row(3).is_err());

    // Box-wall blockage: a 4-cell-tall channel sampled at row 5 exits the box; all wall cells
    // fall back to second = None without panicking.
    let dx = 0.25;
    let mut thin = periodic_channel(2, 4, 4, dx, 1e-4);
    thin.initial_velocity = [0.1, 0.0, 0.0];
    let (_, mut thin_flow) = prepare(&model(1.0, 0.05, thin, musker_procedure(4, 0.05, 0.1)), &[]);
    thin_flow.set_musker_sample_row(5).unwrap();
    assert!(thin_flow.walls().unwrap().wall_cells().all(|w| w.4.is_none()));
    thin_flow.step().unwrap();

    // Solid obstacle blockage: a block placed inside the channel blocks the path to row 3 for
    // wall cells directly beneath/above it, so those cells fall back to second = None while
    // unblocked wall cells still reach row 3.
    let dx = 0.125;
    let mut obs_domain = periodic_channel(4, 8, 4, dx, 1e-4);
    obs_domain.obstacles = vec!["Block".into()];
    obs_domain.initial_velocity = [0.1, 0.0, 0.0];
    let block = obstacle("Block", cuboid([0.25, 0.125, 0.0], [0.5, 0.875, 0.5]), &CUBOID_FACES);
    let (_, mut obs_flow) = prepare(&model(1.0, 0.05, obs_domain, musker_procedure(4, 0.025, 0.1)), &[block]);
    obs_flow.set_musker_sample_row(3).unwrap();
    let walls = obs_flow.walls().unwrap();
    assert!(walls.wall_cells().any(|w| w.4.is_none()), "blocked wall cells must fall back to None");
    assert!(walls.wall_cells().any(|w| w.4.is_some()), "unblocked wall cells must retain a sample cell");
    obs_flow.step().unwrap();

    // One-cell-thick solid layer at j = 1 with a fluid row-3 endpoint at j = 2: an endpoint-only
    // check would return Some(j = 2), whereas walking intermediate cells must return None.
    let mut layer_domain = periodic_channel(4, 8, 4, dx, 1e-4);
    layer_domain.obstacles = vec!["Layer".into()];
    layer_domain.initial_velocity = [0.1, 0.0, 0.0];
    let layer = obstacle("Layer", cuboid([0.25, 0.125, 0.0], [0.5, 0.25, 0.5]), &CUBOID_FACES);
    let (_, mut layer_flow) = prepare(&model(1.0, 0.05, layer_domain, musker_procedure(4, 0.025, 0.1)), &[layer]);
    layer_flow.set_musker_sample_row(3).unwrap();
    let layer_grid = *layer_flow.grid();
    let mut checked_beneath = 0usize;
    for (cell, _, _, _, second) in layer_flow.walls().unwrap().wall_cells() {
        let [i, j, k] = layer_grid.coords(cell);
        if j == 0 && (2..=3).contains(&i) {
            assert!(!layer_flow.is_fluid(layer_grid.index([i, 1, k])), "j = 1 must be solid");
            assert!(layer_flow.is_fluid(layer_grid.index([i, 2, k])), "j = 2 endpoint must be fluid");
            assert!(second.is_none(), "wall cell ({i}, 0, {k}) beneath solid j = 1 must have second = None");
            checked_beneath += 1;
        }
    }
    assert_eq!(checked_beneath, 2 * layer_grid.cells[2]);
    assert!(layer_flow.walls().unwrap().wall_cells().any(|w| w.4.is_some()), "unblocked wall cells must retain a sample cell");
    layer_flow.step().unwrap();
}

#[test]
fn musker_sample_row_is_deterministic_across_threads() {
    let run = |threads: usize| {
        fieldcraft_parallel::with_threads(threads, || {
            let (setup, mut flow) = coarse_musker_channel(12);
            assert!(flow.grid().len() >= 8 * 512, "exercise multiple parallel blocks: {}", flow.grid().len());
            flow.set_musker_sample_row(3).unwrap();
            run_all(&setup, &mut flow);
            (populations_hash(&flow), flow.forces().to_vec())
        })
    };
    let one = run(1);
    let three = run(3);
    assert_eq!(one, three);
}

// ---- Live CPU matching-height channel study (#938, PR #1558 protocol) ----

const STUDY_ENV: &str = "FIELDCRAFT_MUSKER_MATCHING_CPU";
const PER_BLOCK: usize = 32;

struct LeeMoser {
    re_tau: f64,
    bulk: f64,
}

const LM_550: LeeMoser = LeeMoser { re_tau: 543.496, bulk: 1.0 / 5.43496e-2 };
const LM_1000: LeeMoser = LeeMoser { re_tau: 1000.512, bulk: 1.0 / 5.00256e-2 };
const LM_2000: LeeMoser = LeeMoser { re_tau: 1994.756, bulk: 1.0 / 4.58794e-2 };

fn lm_950() -> LeeMoser {
    let w = (950.0 - LM_550.re_tau) / (LM_1000.re_tau - LM_550.re_tau);
    LeeMoser { re_tau: 950.0, bulk: LM_550.bulk + w * (LM_1000.bulk - LM_550.bulk) }
}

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
    rows: Vec<f64>,
    max_mach: f64,
    density_departure: f64,
}

impl Window {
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

fn sample_channel(setup: &Setup, flow: &mut dyn Backend, stride: u64, discard: usize, keep: usize) -> Window {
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

fn study_channel(lm: &LeeMoser, n: usize, mach: f64, sample_row: usize, discard: usize, keep: usize) -> (Setup, Flow, u64) {
    let dx = 1.0 / n as f64;
    let (nx, nz) = ((2.0 * PI / dx).round() as usize, (PI / dx).round() as usize);
    let mut d = periodic_channel(n, nx, nz, dx, 1.0);
    d.initial_velocity = [lm.bulk, 0.0, 0.0];
    let dt = mach * dx / (3f64.sqrt() * lm.bulk);
    let stride = (1.0 / (PER_BLOCK as f64 * dt)).round() as u64;
    let steps = stride * (discard + keep) as u64;
    let p = musker_procedure(steps, dt, 0.1);
    let m = model(1.0, 1.0 / lm.re_tau, d, p);
    let limits = Limits { max_cell_updates: (nx * 2 * n * nz) as u64 * steps, ..Limits::default() };
    let setup = Setup::new(&m, None, &[], &limits).unwrap();
    let mut flow = Flow::new(&setup, &[]).unwrap();
    flow.set_musker_sample_row(sample_row).unwrap();
    seed_perturbed_channel(&mut flow, &setup, lm.bulk);
    (setup, flow, stride)
}

struct StudySpec {
    n: usize,
    lm: LeeMoser,
    mach: f64,
    rows: Vec<usize>,
    discard_blocks: usize,
    keep_blocks: usize,
}

fn parse_study_spec(spec: &str) -> Result<StudySpec, String> {
    let parts: Vec<&str> = spec.split(':').collect();
    if !(3..=4).contains(&parts.len()) {
        return Err(format!("expected {STUDY_ENV}=<N>:<Mach>:<rows>[:<discard>+<keep>], got {spec}"));
    }
    let (n, lm) = match parts[0].parse::<usize>() {
        Ok(n @ (13 | 15)) => (n, lm_950()),
        Ok(n @ (30 | 33)) => (n, LM_2000),
        _ => return Err(format!("expected N in {{13, 15, 30, 33}} in {STUDY_ENV}")),
    };
    let mach: f64 = match parts[1] {
        "0.09" => 0.09,
        "0.1" | "0.10" => 0.10,
        other => return Err(format!("expected Mach 0.09 or 0.10 in {STUDY_ENV}, got {other}")),
    };
    let rows: Vec<usize> =
        parts[2].split(',').map(|s| s.parse::<usize>().map_err(|_| format!("invalid row integer {s:?} in {STUDY_ENV}"))).collect::<Result<_, _>>()?;
    if rows.is_empty() {
        return Err("expected at least one sampling row".into());
    }
    if let Some(&bad) = rows.iter().find(|&&row| row == 0 || row > 2 * n) {
        return Err(format!("sampling row {bad} out of range 1..={} for N = {n} in {STUDY_ENV}", 2 * n));
    }
    let (discard_blocks, keep_blocks) = match parts.get(3) {
        None => (2usize, 2usize),
        Some(win) => {
            let (d, k) = win.split_once('+').ok_or_else(|| "expected <discard>+<keep>".to_string())?;
            let discard = d.parse::<usize>().map_err(|_| format!("invalid discard blocks {d:?}"))?;
            let keep = k.parse::<usize>().map_err(|_| format!("invalid keep blocks {k:?}"))?;
            (discard, keep)
        }
    };
    if keep_blocks == 0 {
        return Err(format!("{STUDY_ENV} keep_blocks must be at least 1, got 0"));
    }
    Ok(StudySpec { n, lm, mach, rows, discard_blocks, keep_blocks })
}

#[test]
fn parse_study_spec_rejects_zero_keep_blocks_and_parses_valid_specs() {
    let parsed = parse_study_spec("13:0.10:1,2,3").unwrap();
    assert_eq!((parsed.n, parsed.rows, parsed.discard_blocks, parsed.keep_blocks), (13, vec![1, 2, 3], 2, 2));
    assert!((parsed.mach - 0.10).abs() < 1e-12);

    let custom = parse_study_spec("33:0.09:2,3:1+4").unwrap();
    assert_eq!((custom.n, custom.rows, custom.discard_blocks, custom.keep_blocks), (33, vec![2, 3], 1, 4));
    assert!((custom.mach - 0.09).abs() < 1e-12);

    let err = parse_study_spec("13:0.10:1,2,3:2+0").err().expect("keep_blocks == 0 must be rejected");
    assert!(err.contains("keep_blocks"), "unexpected error: {err}");

    let zero_row = parse_study_spec("13:0.10:0").err().expect("row 0 must be rejected");
    assert!(zero_row.contains("out of range"), "unexpected error: {zero_row}");

    let oob_row = parse_study_spec("13:0.10:40").err().expect("row > 2*N must be rejected");
    assert!(oob_row.contains("out of range"), "unexpected error: {oob_row}");
}

#[test]
#[ignore = "heavy: set FIELDCRAFT_MUSKER_MATCHING_CPU=13:0.10:1,2,3 (docs/verification.md, #938)"]
fn musker_matching_height_study() {
    let Ok(spec) = std::env::var(STUDY_ENV) else {
        println!("set {STUDY_ENV}=<N>:<Mach>:<rows>[:<discard>+<keep>] to run the CPU Musker matching-height study");
        return;
    };
    let StudySpec { n, lm, mach, rows, discard_blocks, keep_blocks } = parse_study_spec(&spec).unwrap_or_else(|e| panic!("{e}"));
    let discard = discard_blocks * PER_BLOCK;
    let keep = keep_blocks * PER_BLOCK;

    for &sample_row in &rows {
        let t0 = std::time::Instant::now();
        let (setup, mut flow, stride) = study_channel(&lm, n, mach, sample_row, discard, keep);
        let fallback = flow.walls().unwrap().wall_cells().filter(|w| w.4.is_none()).count();
        let h_wm_over_delta = (sample_row as f64 - 0.5) / n as f64;
        let updates = setup.grid.len() as u64 * setup.steps;
        println!(
            "--- Re_τ {}, N {n}, sample_row {sample_row}, fallback wall cells: {fallback}, h_wm/δ {h_wm_over_delta:.5}, Mach {mach:.2}, τ⁺ {:.8}, steps {} ({updates} cell updates), window {discard_blocks}+{keep_blocks} ---",
            lm.re_tau, setup.tau_plus, setup.steps
        );
        let w = sample_channel(&setup, &mut flow, stride, discard, keep);
        let ub = w.bulk.mean();
        let shear = w.shear.mean();
        let u_tau = (shear / setup.density).sqrt();
        let cf = 2.0 * (u_tau / ub).powi(2);
        let start = discard as f64 * stride as f64 * setup.time_step;
        let end = setup.steps as f64 * setup.time_step;
        println!("window t {start:.5}–{end:.5}, elapsed {:.2} s", t0.elapsed().as_secs_f64());
        println!("U_b blocks {:?}, window mean {ub:.6}", w.bulk.means());
        println!("τ_w {shear:.6}, u_τ {u_tau:.6}, C_f {cf:.7} (nominal Lee & Moser {:.7})", 2.0 / lm.bulk.powi(2));
        println!("peak local Mach {:.5}, max |ρ/ρ₀ − 1| {:.5}", w.max_mach, w.density_departure);
        let profile = [30.0, 100.0, 300.0].map(|y| w.u_plus(&setup, u_tau, y));
        println!("U⁺ at y⁺ 30/100/300: {profile:?}");
        for (name, stream) in [("U_b", w.bulk), ("wall stress", w.shear)] {
            if stream.means().len() < fieldcraft_lbm::statistics::MIN_BLOCKS {
                println!("{name} blocks {:?}: inconclusive (< {} blocks)", stream.means(), fieldcraft_lbm::statistics::MIN_BLOCKS);
            } else {
                println!("{name} sampling: {:?}", stream.acceptance());
            }
        }
    }
}
