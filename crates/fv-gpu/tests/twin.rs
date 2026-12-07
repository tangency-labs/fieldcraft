//! The device kernels written in Rust on the host tables are the CPU step.

mod common;
#[path = "../../fv/tests/common/mod.rs"]
mod fv_common;

use common::bound::{gradient_norm, imposed_of, max_stencil, step_errors};
use common::cases::{self, Case};
use common::num::{Num, Tracked};
use common::twin::{self, Fields, View};
use fieldcraft_fv::Limits;
use fieldcraft_fv::pressure::{SolveWork, for_zone};
use fieldcraft_fv::step::{Solver, State};
use fieldcraft_fv_gpu::layout::NO_CELL;
use fieldcraft_fv_gpu::tables::Tables;
use fv_common::max_abs;

/// The unit round-off of f64.
const UNIT: f64 = 1.0 / (1u64 << 53) as f64;
/// The line solve's agreement with the factor (the CPU line solve's own test): δ_s = this × the step's largest pressure change.
const SOLVE_AGREEMENT: f64 = 1.0 / (1u64 << 40) as f64;

/// The twin's state of parity `p` as a CPU state at `time`.
fn unpack(tables: &Tables, f: &Fields<f64>, p: usize, time: f64) -> State {
    let rho_ref = tables.constants.rho_ref;
    let mut density = vec![rho_ref; tables.cells];
    let mut momentum = vec![[0.0; 3]; tables.cells];
    for (slot, &cell) in tables.layout.cell_of_slot().iter().enumerate() {
        if cell != NO_CELL {
            let r = f.st[p][slot];
            density[cell as usize] = rho_ref + r[3];
            momentum[cell as usize] = [r[0], r[1], r[2]];
        }
    }
    let mut flux = vec![0.0; tables.faces];
    for (phi, &face) in tables.layout.face_order().iter().enumerate() {
        flux[face as usize] = f.fl[p][phi];
    }
    State { time, density, momentum, flux }
}

fn run(case: &Case) {
    let limits = Limits::default();
    let boundaries = case.boundaries();
    let mesh = &case.mesh;
    let mut solver = Solver::new(mesh, &boundaries, case.fluid, case.dt, &*case.initial, &limits).expect("solver");
    let tables = Tables::new(mesh, &boundaries, case.fluid, case.dt, &limits).expect("tables");
    let mut view = View { tables: &tables, rounded: false, clock: [1.0, 0.0, 1.0, 0.0] };
    let (cells, flux) = tables.pack(solver.state()).expect("pack");
    let mut f = Fields::<f64>::zeros(&tables);
    f.st[0] = cells.clone();
    f.st[1] = cells;
    f.fl[0] = flux;

    // The CPU's own solve at τ = 2⁻⁵³, on the twin's right side.
    let (_, line_solve) = for_zone(mesh, &boundaries, case.fluid.sound_speed, case.dt, f64::EPSILON / 2.0, &limits).expect("zone");
    let mut work = SolveWork::new(&line_solve);
    let cell_of_slot = tables.layout.cell_of_slot().to_vec();
    let mut solve = |_: &View, f: &mut Fields<f64>| {
        let mut b = vec![0.0; mesh.cells()];
        let mut x = vec![0.0; mesh.cells()];
        for (slot, &cell) in cell_of_slot.iter().enumerate() {
            if cell != NO_CELL {
                b[cell as usize] = f.rhs[slot];
            }
        }
        line_solve.solve(&b, &mut x, &mut work).expect("solve");
        for (slot, &cell) in cell_of_slot.iter().enumerate() {
            if cell != NO_CELL {
                f.xa[slot] = x[cell as usize];
            }
        }
    };

    let viscous_dt = Solver::viscous_time_step(mesh, &boundaries, &case.fluid).expect("viscous limit");
    let k_grad = gradient_norm(mesh, &boundaries).expect("gradient norm");
    let stencil = max_stencil(mesh, &boundaries).expect("stencil size");
    let c2 = case.fluid.sound_speed * case.fluid.sound_speed;
    let (mut sum_rho, mut sum_m) = (0.0, 0.0);
    let (mut worst_rho, mut worst_m, mut worst_flux) = (0.0f64, 0.0f64, 0.0f64);
    let mut earlier: Option<State> = None;
    for n in 0..case.steps {
        let before = solver.state().clone();
        solver.step().expect("cpu step");
        let after = solver.state();
        view.clock = tables.clock(before.time);
        twin::step(&view, n % 2, n == 0, &mut f, &mut solve);
        let imposed = imposed_of(mesh, &boundaries, case.dt, &before, earlier.as_ref());
        let ours = unpack(&tables, &f, (n + 1) % 2, after.time);
        let delta_s = SOLVE_AGREEMENT * max_abs(before.density.iter().zip(&after.density).map(|(a, b)| c2 * (b - a)));
        let (e_rho, e_m) = step_errors(UNIT, mesh, &case.fluid, case.dt, viscous_dt, k_grad, stencil, &before, after, delta_s, &imposed);
        sum_rho += e_rho;
        sum_m += e_m;
        let d_rho = max_abs(ours.density.iter().zip(&after.density).map(|(a, b)| a - b));
        let d_m = max_abs(ours.momentum.iter().zip(&after.momentum).flat_map(|(a, b)| (0..3).map(move |k| a[k] - b[k])));
        let d_flux = max_abs(ours.flux.iter().zip(&after.flux).map(|(a, b)| a - b)) / max_abs(after.flux.iter().copied()).max(f64::MIN_POSITIVE);
        worst_rho = worst_rho.max(d_rho / sum_rho);
        worst_m = worst_m.max(d_m / sum_m);
        worst_flux = worst_flux.max(d_flux);
        assert!(d_rho <= sum_rho, "{}: step {n}: |ρ_twin − ρ_cpu| = {d_rho:e} is past its bound {sum_rho:e}", case.name);
        assert!(d_m <= sum_m, "{}: step {n}: |m_twin − m_cpu| = {d_m:e} is past its bound {sum_m:e}", case.name);
        earlier = Some(before);
    }
    println!(
        "{}: ρ_line {:.3}, k {} (device τ) {} (f64 τ), measured/bound ρ {:.2e} m {:.2e}, flux {:.2e}",
        case.name,
        tables.rho,
        tables.iterations(),
        line_solve.iterations(),
        worst_rho,
        worst_m,
        worst_flux
    );
}

#[test]
fn the_twin_is_the_cpu_step() {
    for case in cases::all() {
        run(&case);
    }
}

/// The twin's sweeps are the device's line solve (its trimmed lines) at the same τ and sweep count; the step test
/// compares the step with the CPU's own solve.
#[test]
fn the_twin_sweeps_are_the_line_solve() {
    let limits = Limits::default();
    for case in cases::all() {
        let boundaries = case.boundaries();
        let mesh = &case.mesh;
        let tables = Tables::new(mesh, &boundaries, case.fluid, case.dt, &limits).expect("tables");
        let (_, line_solve) =
            fieldcraft_fv_gpu::tables::device_solve(mesh, &boundaries, case.fluid.sound_speed, case.dt, fieldcraft_fv_gpu::tables::TAU, &limits)
                .expect("device solve");
        assert_eq!(line_solve.iterations(), tables.iterations(), "{}", case.name);
        let view = View { tables: &tables, rounded: false, clock: [1.0, 0.0, 1.0, 0.0] };
        let mut f = Fields::<f64>::zeros(&tables);
        let mut b = vec![0.0; mesh.cells()];
        let mut seed: u64 = 0x2545_f491_4f6c_dd1d;
        for (cell, value) in b.iter_mut().enumerate() {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            *value = ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * (1.0 + (cell % 7) as f64);
        }
        for (slot, &cell) in tables.layout.cell_of_slot().iter().enumerate() {
            if cell != NO_CELL {
                f.rhs[slot] = b[cell as usize];
            }
        }
        twin::sweeps(&view, &mut f);
        let mut x = vec![0.0; mesh.cells()];
        line_solve.solve(&b, &mut x, &mut SolveWork::new(&line_solve)).expect("solve");
        let scale = max_abs(x.iter().copied());
        let worst = tables.layout.cell_of_slot().iter().enumerate().filter(|(_, c)| **c != NO_CELL).map(|(slot, &c)| f.xa[slot] - x[c as usize]);
        let worst = max_abs(worst);
        println!("{}: sweeps differ from the line solve by {:.2e} of max|x|", case.name, worst / scale);
        assert!(worst <= SOLVE_AGREEMENT * scale, "{}: {worst:e} against {scale:e}", case.name);
    }
}

/// The tracked number computes the f64 values, with a finite error bound, through a whole step.
#[test]
fn the_tracked_step_has_the_f64_values() {
    let limits = Limits::default();
    let case = cases::walls_and_outflow(fieldcraft_model::ElementKind::Hex8);
    let boundaries = case.boundaries();
    let solver = Solver::new(&case.mesh, &boundaries, case.fluid, case.dt, &*case.initial, &limits).expect("solver");
    let tables = Tables::new(&case.mesh, &boundaries, case.fluid, case.dt, &limits).expect("tables");
    let view = View { tables: &tables, rounded: true, clock: [1.0, 0.0, 1.0, 0.0] };
    let (cells, flux) = tables.pack(solver.state()).expect("pack");
    let mut exact = Fields::<f64>::zeros(&tables);
    let mut tracked = Fields::<Tracked>::zeros(&tables);
    for p in 0..2 {
        exact.st[p] = cells.iter().map(|r| r.map(|x| f64::from(x as f32))).collect();
        tracked.st[p] = exact.st[p].iter().map(|r| r.map(Tracked::leaf)).collect();
    }
    exact.fl[0] = flux.iter().map(|&x| f64::from(x as f32)).collect();
    tracked.fl[0] = exact.fl[0].iter().map(|&x| Tracked::leaf(x)).collect();
    twin::step(&view, 0, true, &mut exact, &mut |v, f| twin::sweeps(v, f));
    twin::step(&view, 0, true, &mut tracked, &mut |v, f| twin::sweeps(v, f));
    let mut worst = 0.0f64;
    for (a, b) in exact.st[1].iter().zip(&tracked.st[1]) {
        for k in 0..4 {
            assert_eq!(a[k], b[k].v);
            assert!(b[k].e.is_finite() && b[k].e >= 0.0);
            worst = worst.max(b[k].e);
        }
    }
    println!("tracked step: largest error bound {worst:.3e} unit round-offs");
}
