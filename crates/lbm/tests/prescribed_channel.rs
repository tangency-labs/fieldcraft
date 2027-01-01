//! The `musker` wall model (Malaspinas & Sagaut, `crates/lbm/src/wall.rs`) in a steady channel whose eddy viscosity is
//! held ([`Flow::hold_eddy_viscosity`]): with nothing left to a turbulence model, the velocity of every row follows
//! from the lattice's own steady momentum balance, and what the wall model does to it is exact (#1290).
//!
//! # The steady solution
//! Rows j = 0 … N − 1 from the wall to the centre line, y_j = (j + ½)/N, lattice units with ρ = 1, body acceleration
//! a = u_τ²/N, stress T(y) = u_τ² (1 − y). With Π_j the non-equilibrium shear flux a row collides from, Π*_j = (1 − ω_j) Π_j
//! and the identities of `crates/lbm/src/sa_layer.rs`:
//! - the plane above row j carries `−(u_{j+1} − u_j)/6 + ½ (Π*_j + Π*_{j+1}) = −T_{j+½}`;
//! - a fluid row's own flux is `−2 T_j − Π*_j`, and the hybrid collision rebuilds from `Π_j = σ (−2 T_j − Π*_j) − (1 − σ) g_j/(3 ω_j)`,
//!   g_j the centred difference of u (`crates/lbm/src/hrr.rs`), so `Π_j = (−2 σ T_j − (1 − σ) g_j/(3 ω_j)) / (1 + σ (1 − ω_j))`;
//! - the rebuilt wall row's own flux is twice the non-equilibrium part of the population that came from row 1,
//!   `−(u_1 − u_0)/3 − a/3 + Π*_1` (a/3: the rebuild's stored velocity u_0 − a/2 and the force's a/6 in row 1's population), and
//!   its g_0 is the one-sided u_1 − u_0;
//! - u_0 and ω_0 are the wall law's for the speed u_1.
//!
//! That is a linear system for the velocities at a given friction velocity u_τ* of the law, and u_1 = ũ(y_1; u_τ*) closes
//! it. [`steady`] solves it with no lattice; the tests compare the flow with it row by row.

mod common;

use common::*;
use fieldcraft_lbm::lattice::Q;
use fieldcraft_lbm::wall::{first_link_viscosity, musker, musker_friction, wall_law};
use fieldcraft_lbm::{Backend, Flow};
use fieldcraft_model::{Collision, FaceCondition, HrrSigma, Procedure, Turbulence, WallModel};

/// The hybrid collision's σ.
const SIGMA: f64 = 0.99;
/// The centre-line velocity in lattice units.
const SPEED: f64 = 0.2;

/// The eddy viscosity held in the channel.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Held {
    /// ν + ν_t = T / (∂ũ/∂y): Musker's profile is the exact solution.
    Law,
    /// Prandtl's mixing length with Van Driest's damping, l = κ y (1 − exp(−y⁺/26)), κ = 0.4.
    MixingLength,
}

/// A channel at Re_τ `re` with `n` rows per half-height.
#[derive(Debug, Clone, Copy)]
struct Case {
    re: f64,
    n: usize,
    held: Held,
    collision: Collision,
    first_link: bool,
}

impl Case {
    fn y(&self, j: usize) -> f64 {
        (j as f64 + 0.5) / self.n as f64
    }

    /// The exact shear dU⁺/d(y/δ) at y/δ.
    fn shear(&self, y: f64) -> f64 {
        match self.held {
            Held::Law => self.re * musker(y * self.re).1,
            Held::MixingLength => {
                // (1/Re_τ + l² U') U' = 1 − y.
                let l = 0.4 * y * (1.0 - libm::exp(-y * self.re / 26.0));
                let (nu, t) = (1.0 / self.re, 1.0 - y);
                2.0 * t / (nu + (nu * nu + 4.0 * l * l * t).sqrt())
            }
        }
    }

    /// u_τ in lattice units: [`SPEED`] over the exact centre-line velocity (Simpson's rule on 4000 intervals).
    fn friction(&self) -> f64 {
        SPEED / self.profile(4000).0
    }

    /// The exact centre-line and bulk velocities over u_τ, by Simpson's rule on `m` intervals.
    fn profile(&self, m: usize) -> (f64, f64) {
        let h = 1.0 / m as f64;
        let (mut u, mut bulk) = (0.0, 0.0);
        for i in 0..m {
            let y = i as f64 * h;
            let (a, b, c) = (self.shear(y), self.shear(y + 0.5 * h), self.shear(y + h));
            // The cubic through u and its slopes, for the bulk.
            let next = u + h / 6.0 * (a + 4.0 * b + c);
            bulk += h * (0.5 * (u + next) + h / 12.0 * (a - c));
            u = next;
        }
        (u, bulk)
    }

    /// ν + ν_t of each row (lattice units), before the wall model takes row 0's.
    fn viscosities(&self, ut: f64) -> Vec<f64> {
        (0..self.n).map(|j| ut * self.n as f64 * (1.0 - self.y(j)) / self.shear(self.y(j))).collect()
    }
}

/// Solve `a x = b` by elimination with partial pivoting.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for i in 0..n {
        let p = (i..n).max_by(|&p, &q| a[p][i].abs().total_cmp(&a[q][i].abs())).unwrap();
        a.swap(i, p);
        b.swap(i, p);
        for r in i + 1..n {
            let (above, below) = a.split_at_mut(r);
            let (pivot, row) = (&above[i], &mut below[0]);
            let f = row[i] / pivot[i];
            for (x, p) in row.iter_mut().zip(pivot).skip(i) {
                *x -= f * p;
            }
            b[r] -= f * b[i];
        }
    }
    for i in (0..n).rev() {
        b[i] = (b[i] - (i + 1..n).map(|c| a[i][c] * b[c]).sum::<f64>()) / a[i][i];
    }
    b
}

/// The steady velocities of the rows over u_τ and the law's u_τ*/u_τ (module docs).
fn steady(case: &Case) -> (Vec<f64>, f64) {
    let n = case.n;
    let ut = case.friction();
    let (nu, a) = (ut * n as f64 / case.re, ut * ut / n as f64);
    let stress = |y: f64| ut * ut * (1.0 - y);
    let hybrid = if case.collision == Collision::Hrr { SIGMA } else { 1.0 };
    let rows = |s: f64| -> Vec<f64> {
        let target = s * musker(1.5 * s / nu).0;
        let mut viscosity = case.viscosities(ut);
        let (wall, nu_t) = wall_law(target, 0.5, 1.5, nu);
        viscosity[0] = nu + nu_t;
        let mut sigma = vec![hybrid; n];
        if case.first_link {
            viscosity[0] = first_link_viscosity(target, a, nu).unwrap();
            sigma[0] = 1.0;
        }
        let omega: Vec<f64> = viscosity.iter().map(|v| 1.0 / (3.0 * v + 0.5)).collect();
        // Affine functions of the velocities: n coefficients and a constant.
        let add = |terms: &[(f64, &[f64])]| -> Vec<f64> { (0..=n).map(|k| terms.iter().map(|(c, v)| c * v[k]).sum()).collect() };
        let unit = |k: usize| -> Vec<f64> { (0..=n).map(|i| if i == k { 1.0 } else { 0.0 }).collect() };
        let one = unit(n);
        // Π* of the rows; the centre line mirrors row n − 1.
        let mut post: Vec<Vec<f64>> = vec![Vec::new(); n];
        for j in (0..n).rev() {
            let (w, sg) = (omega[j], sigma[j]);
            let (below, above) = (unit(j.saturating_sub(1)), unit((j + 1).min(n - 1)));
            let flux = if j == 0 {
                let step = add(&[(1.0, &above), (-1.0, &below)]);
                add(&[(-sg / 3.0, &step), (-sg * a / 3.0, &one), (sg, &post[1]), (-(1.0 - sg) / (3.0 * w), &step)])
            } else {
                let g = add(&[(0.5, &above), (-0.5, &below)]);
                let own = add(&[(-2.0 * sg * stress(case.y(j)), &one), (-(1.0 - sg) / (3.0 * w), &g)]);
                add(&[(1.0 / (1.0 + sg * (1.0 - w)), &own)])
            };
            post[j] = add(&[(1.0 - w, &flux)]);
        }
        let (mut m, mut b) = (vec![unit(0)[..n].to_vec()], vec![wall]);
        for j in 0..n - 1 {
            let plane = stress((j + 1) as f64 / n as f64);
            let row = add(&[(-1.0 / 6.0, &unit(j + 1)), (1.0 / 6.0, &unit(j)), (0.5, &post[j]), (0.5, &post[j + 1]), (plane, &one)]);
            m.push(row[..n].to_vec());
            b.push(-row[n]);
        }
        solve(m, b)
    };
    // u_τ* where row 1 moves at the law's speed.
    let miss = |s: f64| rows(s)[1] - s * musker(1.5 * s / nu).0;
    let (mut lo, mut hi) = (0.7 * ut, 1.6 * ut);
    assert!(miss(lo) * miss(hi) < 0.0, "{case:?}: no root");
    for _ in 0..f64::MANTISSA_DIGITS {
        let mid = 0.5 * (lo + hi);
        if miss(lo) * miss(mid) <= 0.0 { hi = mid } else { lo = mid }
    }
    let s = 0.5 * (lo + hi);
    (rows(s).iter().map(|u| u / ut).collect(), s / ut)
}

/// The channel, two walls 2 N rows apart and one cell along x and z, from the exact profile.
fn channel(case: &Case) -> Flow {
    let (n, dx) = (case.n, 1.0 / case.n as f64);
    let mut d = domain([0.0; 3], [dx, 2.0, dx], dx);
    for f in [&mut d.faces.x_min, &mut d.faces.x_max, &mut d.faces.z_min, &mut d.faces.z_max] {
        *f = FaceCondition::Periodic {};
    }
    d.acceleration = [1.0, 0.0, 0.0];
    let ut = case.friction();
    let dt = ut * dx;
    let mut p = collide(1e6 * dt, dt, None, case.collision);
    if let Procedure::Fluid { turbulence, sigma, .. } = &mut p {
        *turbulence = Some(Turbulence::Smagorinsky { constant: 0.1, prandtl: 0.9, van_driest: None, wall_model: Some(WallModel::Musker) });
        *sigma = (case.collision == Collision::Hrr).then_some(HrrSigma::Value(SIGMA));
    }
    let (setup, mut flow) = prepare(&model(1.0, 1.0 / case.re, d, p), &[]);
    assert!((setup.velocity_scale() * ut - 1.0).abs() < 1e-12, "u_τ is {ut} lattice units");
    let row = |cell: usize, grid: &fieldcraft_lbm::voxel::Grid| {
        let j = grid.coords(cell)[1];
        j.min(2 * n - 1 - j)
    };
    let grid = *flow.grid();
    // The exact velocity of each row, by Simpson's rule from row to row.
    let (mut start, mut u, mut y) = (Vec::with_capacity(n), 0.0, 0.0);
    for j in 0..n {
        let h = (case.y(j) - y) / 200.0;
        for _ in 0..200 {
            u += h / 6.0 * (case.shear(y) + 4.0 * case.shear(y + 0.5 * h) + case.shear(y + h));
            y += h;
        }
        start.push(u * ut);
    }
    flow.set_equilibrium(|cell| (1.0, [start[row(cell, &grid)], 0.0, 0.0]));
    let (nu, held) = (ut * n as f64 / case.re, case.viscosities(ut));
    flow.hold_eddy_viscosity((0..grid.len()).map(|cell| (held[row(cell, &grid)] - nu).max(0.0)).collect()).unwrap();
    flow.set_musker_first_link(case.first_link).unwrap();
    flow
}

/// The rows' velocities over u_τ: the wall row's as the model rebuilds it, the others' moments.
fn velocities(case: &Case, flow: &Flow) -> Vec<f64> {
    let ut = case.friction();
    let wall = flow.walls().unwrap().modelled(0).unwrap().0[0];
    (0..case.n).map(|j| if j == 0 { wall } else { flow.moments(flow.grid().index([0, j, 0])).unwrap().1[0] } / ut).collect()
}

/// Run until no row moves by more than `still` u_τ in a time δ/u_τ: the rows over u_τ.
fn settle(case: &Case, still: f64) -> Vec<f64> {
    fieldcraft_parallel::with_threads(1, || {
        let mut flow = channel(case);
        let turn = (case.n as f64 / case.friction()).ceil() as usize;
        let mut last: Option<Vec<f64>> = None;
        for _ in 0..400 {
            for _ in 0..turn {
                flow.step().unwrap();
            }
            let now = velocities(case, &flow);
            if last.is_some_and(|l| l.iter().zip(&now).all(|(a, b)| (a - b).abs() < still)) {
                return now;
            }
            last = Some(now);
        }
        panic!("{case:?} does not settle");
    })
}

/// C_f of the rows' bulk velocity against the exact one, in %.
fn friction_error(case: &Case, u: &[f64]) -> f64 {
    let mean = u.iter().sum::<f64>() / u.len() as f64;
    100.0 * ((case.profile(4000).1 / mean).powi(2) - 1.0)
}

/// Settle `case` and hold it to [`steady`] row by row: the law's u_τ*/u_τ.
fn check(case: &Case) -> f64 {
    let u = settle(case, STILL);
    let (want, _) = steady(case);
    let off = u.iter().zip(&want).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    let read = musker_friction(u[1], 1.5, case.n as f64 / case.re);
    println!(
        "{case:?}: u_τ*/u_τ {read:.5}, C_f {:+.2} % (derived {:+.2} %), rows off the derived by {off:.1e} u_τ",
        friction_error(case, &u),
        friction_error(case, &want)
    );
    assert!(off < ROWS, "{case:?}: {off:e}");
    read
}

/// The velocities count as steady when no row moves by this much (in u_τ) in a time δ/u_τ.
const STILL: f64 = 1e-6;
/// The largest distance of a row from the derived solution (in u_τ). The profile still creeps when the run stops: the
/// slowest mode decays over some 10 δ/u_τ at these viscosities, so about 10 [`STILL`] is left (1.1e-5 to 1.7e-5
/// measured, in every case); three times the largest.
const ROWS: f64 = 5e-5;

/// The `musker` wall reads a friction velocity above the wall's own where the exact solution is its own law: the lattice
/// steps from the wall cell to the second by the trapezoid rule on the shear, not by the law's difference (#1290). Every
/// row is where the steady solution puts it.
#[test]
fn the_musker_wall_steps_to_its_second_cell_by_the_trapezoid_rule() {
    let case = |collision| Case { re: 1000.0, n: 8, held: Held::Law, collision, first_link: false };
    let read = [check(&case(Collision::Regularized)), check(&case(Collision::Hrr))];
    assert!(read.iter().all(|r| *r > 1.05), "{read:?}");
}

/// With the first link on, the wall reproduces its law and the exact transfer of the stress: with the regularized
/// collision it reads the wall's own friction velocity to the run's bar. With the hybrid one what is left is the blend's
/// in the rows above, as derived.
#[test]
fn the_first_link_reads_the_walls_own_friction_velocity() {
    let case = |collision| Case { re: 1000.0, n: 8, held: Held::Law, collision, first_link: true };
    let read = [check(&case(Collision::Regularized)), check(&case(Collision::Hrr))];
    assert!((read[0] - 1.0).abs() < ROWS, "{read:?}");
    assert!((read[1] - steady(&case(Collision::Hrr)).1).abs() < ROWS, "{read:?}");
}

/// The first link is refused outside its premises and in a checkpoint; turned off again, the flow is the one it would be
/// without it, bit for bit.
#[test]
fn the_first_link_is_refused_outside_its_premises_and_off_changes_nothing() {
    let case = Case { re: 1000.0, n: 8, held: Held::Law, collision: Collision::Hrr, first_link: false };
    let mut trt = channel(&Case { collision: Collision::Trt, ..case });
    assert!(trt.set_musker_first_link(true).unwrap_err().to_string().contains("regularized"));
    let (_, mut laminar) = prepare(&model(1.0, 0.01, domain([0.0; 3], [1.0; 3], 0.25), collide(1.0, 0.1, None, Collision::Regularized)), &[]);
    assert!(laminar.set_musker_first_link(true).unwrap_err().to_string().contains("musker"));
    assert!(!laminar.musker_first_link());
    let (mut plain, mut off, mut on) = (channel(&case), channel(&case), channel(&case));
    off.set_musker_first_link(true).unwrap();
    off.set_musker_first_link(false).unwrap();
    on.set_musker_first_link(true).unwrap();
    for _ in 0..100 {
        for f in [&mut plain, &mut off, &mut on] {
            f.step().unwrap();
        }
    }
    let bits = |f: &Flow| -> Vec<u64> { (0..Q).flat_map(|q| (0..f.grid().len()).map(move |c| f.population(q, c).to_bits())).collect() };
    assert!(bits(&plain) == bits(&off), "off is not the plain flow bit for bit");
    assert!(bits(&plain) != bits(&on));
}

/// A held eddy viscosity needs Smagorinsky's model and one finite value ≥ 0 per cell, and a checkpoint refuses it.
#[test]
fn a_bad_held_eddy_viscosity_is_refused() {
    let mut flow = channel(&Case { re: 1000.0, n: 8, held: Held::Law, collision: Collision::Regularized, first_link: false });
    let n = flow.grid().len();
    for bad in [vec![0.0; n - 1], vec![f64::NAN; n], vec![f64::INFINITY; n], vec![-1e-3; n]] {
        assert!(flow.hold_eddy_viscosity(bad).is_err());
    }
    assert!(flow.eddy_viscosity_held());
    // The memory it reports counts the field held.
    let counted = [n, 2 * n].map(|capacity| {
        let mut values = Vec::with_capacity(capacity);
        values.resize(n, 0.0);
        let held = (values.capacity() * size_of::<f64>()) as u64;
        flow.hold_eddy_viscosity(values).unwrap();
        flow.heap_bytes() - held
    });
    assert_eq!(counted[0], counted[1]);
    let refused = flow.checkpoint(&mut Sink).unwrap_err().to_string();
    assert!(refused.contains("eddy viscosity"), "{refused}");
    flow.set_musker_first_link(true).unwrap();
    let refused = flow.checkpoint(&mut Sink).unwrap_err().to_string();
    assert!(refused.contains("first link"), "{refused}");
    let (_, mut laminar) = prepare(&model(1.0, 0.01, domain([0.0; 3], [1.0; 3], 0.25), collide(1.0, 0.1, None, Collision::Regularized)), &[]);
    assert!(laminar.hold_eddy_viscosity(vec![0.0; 64]).is_err());
}

/// An archive that drops what it is given.
struct Sink;

impl fieldcraft_lbm::checkpoint::Archive for Sink {
    fn loading(&self) -> bool {
        false
    }
    fn bytes(&mut self, _: &mut [u8]) -> fieldcraft_lbm::Result<()> {
        Ok(())
    }
}

/// Both collisions on finer grids with `held`.
fn finer_grids(held: Held) {
    for collision in [Collision::Regularized, Collision::Hrr] {
        for (re, n) in [(1000.0, 16), (1000.0, 32), (2000.0, 16), (2000.0, 32)] {
            for first_link in [false, true] {
                check(&Case { re, n, held, collision, first_link });
            }
        }
    }
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn the_channel_on_its_own_law_follows_the_steady_solution_on_finer_grids() {
    finer_grids(Held::Law);
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn the_channel_on_a_mixing_length_follows_the_steady_solution_on_finer_grids() {
    finer_grids(Held::MixingLength);
}
