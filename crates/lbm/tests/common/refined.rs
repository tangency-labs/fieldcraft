//! Helpers of the refined-level tests: a domain's refinement boxes, the owned cells of a refined run, the plane
//! Poiseuille error over a list of boxes.

use super::{collide, domain, model};
use fieldcraft_lbm::refine::Refined;
use fieldcraft_lbm::{Limits, Setup};
use fieldcraft_model::{BoxFaces, Collision, FaceCondition, FluidDomain, HrrSigma, Model, Procedure, Refinement, Turbulence};

pub const PERIODIC: FaceCondition = FaceCondition::Periodic {};

pub fn periodic_all(mut d: FluidDomain) -> FluidDomain {
    d.faces = BoxFaces { x_min: PERIODIC, x_max: PERIODIC, y_min: PERIODIC, y_max: PERIODIC, z_min: PERIODIC, z_max: PERIODIC };
    d
}

pub fn level(l: u32, min: [f64; 3], max: [f64; 3]) -> Refinement {
    Refinement { level: l, min, max }
}

pub fn refined(m: &Model, obstacles: &[fieldcraft_lbm::Obstacle]) -> (Vec<Setup>, Refined) {
    let setups = Setup::levels(m, None, obstacles, &Limits::default()).expect("the refined setup");
    let r = Refined::new(&setups, obstacles).expect("the refined flow");
    (setups, r)
}

/// Every owned fluid cell of every level, as (level, cell).
pub fn owned(r: &Refined) -> Vec<(usize, usize)> {
    r.levels()
        .iter()
        .enumerate()
        .flat_map(|(l, f)| (0..f.grid().len()).filter(move |&c| f.is_fluid(c) && f.is_owned(c)).map(move |c| (l, c)))
        .collect()
}

/// A level's velocity in model units at a cell.
pub fn model_velocity(setups: &[Setup], r: &Refined, l: usize, c: usize) -> ([f64; 3], f64) {
    let (rho, u) = r.levels()[l].moments(c).expect("a fluid cell has moments");
    let s = setups[l].velocity_scale();
    (u.map(|v| v * s), rho)
}

/// The relative round-off of one [`Refined::mass`]: on each level a running sum of the 19 populations of every owned
/// cell, then a sum over the levels scaled by exact powers of two. A recursive sum of k non-negative terms is within
/// γ_(k−1) ≈ (k − 1) ε/2 of their total (Higham, *Accuracy and Stability of Numerical Algorithms*, 2002, §4.2).
pub fn mass_round_off(r: &Refined) -> f64 {
    let largest = r.levels().iter().map(|f| (0..f.grid().len()).filter(|&c| f.is_fluid(c) && f.is_owned(c)).count()).max().unwrap_or(0);
    (19 * largest + r.levels().len()) as f64 * f64::EPSILON / 2.0
}

/// The plane Poiseuille profile of a channel `[0, 1]` high with the refinement `boxes` (periodic in x and z, driven
/// by `a = 8 ν umax`). Returns the largest errors over the owned cells: streamwise relative to `umax`, and the cross
/// components in lattice units.
pub fn poiseuille_errors(boxes: Vec<Refinement>, dx: f64, nu: f64, umax: f64, collision: Collision) -> (f64, f64) {
    let a = 8.0 * nu * umax;
    let mut d = domain([0.0; 3], [2.0 * dx, 1.0, 2.0 * dx], dx);
    d.faces.x_min = PERIODIC;
    d.faces.x_max = PERIODIC;
    d.faces.z_min = PERIODIC;
    d.faces.z_max = PERIODIC;
    d.acceleration = [a, 0.0, 0.0];
    d.refinement = boxes;
    let m = model(1.0, nu, d, collide(4.0 / nu, dx * dx, None, collision));
    let (setups, mut r) = refined(&m, &[]);
    r.synchronise().unwrap();
    for _ in 0..setups[0].steps {
        r.step().unwrap();
    }
    let (mut streamwise, mut cross) = (0.0f64, 0.0f64);
    for (l, c) in owned(&r) {
        let y = r.levels()[l].grid().centre(c)[1];
        let exact = a / (2.0 * nu) * y * (1.0 - y);
        let (u, _) = model_velocity(&setups, &r, l, c);
        streamwise = streamwise.max((u[0] - exact).abs() / umax);
        let (_, lattice) = r.levels()[l].moments(c).expect("a fluid cell has moments");
        cross = cross.max(lattice[1].abs()).max(lattice[2].abs());
    }
    (streamwise, cross)
}

/// Taylor–Green's relative velocity error and mass drift at `n` cells per period on the refinement `boxes` (ν 0.1,
/// lattice speed 0.1, the time step dx² over 1/(2ν)): a periodic box `[0, 2π]²` one cell thick in z.
pub fn taylor_green(boxes: Vec<Refinement>, n: usize, collision: Collision, turbulence: Option<Turbulence>) -> (f64, f64) {
    let l = 2.0 * std::f64::consts::PI;
    let (nu, u0) = (0.1, 0.1);
    let dx = l / n as f64;
    let dt = dx * dx;
    let mut d = periodic_all(domain([0.0; 3], [l, l, dx], dx));
    d.refinement = boxes;
    let m = model(1.0, nu, d, les(collide(1.0 / (2.0 * nu), dt, None, collision), turbulence, false));
    let (setups, mut r) = refined(&m, &[]);
    let k = dt / dx;
    for lv in 0..r.levels().len() {
        let grid = *r.levels()[lv].grid();
        r.level_mut(lv).expect("a level").set_equilibrium(|c| {
            let p = grid.centre(c);
            let (x, y): (f64, f64) = (p[0], p[1]);
            let u = [-u0 * k * x.cos() * y.sin(), u0 * k * x.sin() * y.cos(), 0.0];
            let rho = 1.0 - 3.0 * (u0 * k).powi(2) * ((2.0 * x).cos() + (2.0 * y).cos()) / 4.0;
            (rho, u)
        });
    }
    r.synchronise().unwrap();
    let mass0 = r.mass();
    for _ in 0..setups[0].steps {
        r.step().unwrap();
    }
    let t = setups[0].steps as f64 * dt;
    let decay = (-2.0 * nu * t).exp();
    let (mut num, mut den) = (0.0, 0.0);
    for (lv, c) in owned(&r) {
        let p = r.levels()[lv].grid().centre(c);
        let exact = -u0 * decay * p[0].cos() * p[1].sin();
        let w = 0.125f64.powi(lv as i32);
        let (u, _) = model_velocity(&setups, &r, lv, c);
        num += w * (u[0] - exact).powi(2);
        den += w * exact * exact;
    }
    let drift = ((r.mass() - mass0) / mass0).abs();
    ((num / den).sqrt(), drift)
}

/// Smagorinsky's model of the refined tests: Lilly's C_s 0.17 (the model docs).
pub fn smagorinsky() -> Turbulence {
    Turbulence::Smagorinsky { constant: 0.17, prandtl: 0.9, van_driest: None, wall_model: None }
}

/// Vreman's model of the refined tests: C_s 0.18 (Jacob et al. 2018, §5).
pub fn vreman() -> Turbulence {
    Turbulence::Vreman { constant: 0.18, prandtl: 0.9, wall_model: None }
}

/// `p` with a subgrid model and, with `dynamic`, the hybrid collision's dynamic σ (`refinement.rs`'s fluid set-up).
pub fn les(mut p: Procedure, turbulence: Option<Turbulence>, dynamic: bool) -> Procedure {
    if let Procedure::Fluid { turbulence: model, sigma, .. } = &mut p {
        *model = turbulence;
        if dynamic {
            *sigma = Some(HrrSigma::Dynamic);
        }
    }
    p
}
