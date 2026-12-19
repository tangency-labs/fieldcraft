//! Common perturbed blunt profile for the GPU channel studies. The half-height is 1;
//! the lower wall is at y = 0 for halfway links and Δx/2 for the on-node bounce.

use std::f64::consts::PI;

use fieldcraft_lbm::{Flow, Setup};

pub(super) fn seed(flow: &mut Flow, setup: &Setup, bulk: f64, wall_y: f64) {
    let grid = *flow.grid();
    let [nx, _, nz] = grid.cells;
    let (kx, kz) = (2.0 * PI / (nx as f64 * grid.spacing), 2.0 * PI / (nz as f64 * grid.spacing));
    let to_lattice = 1.0 / setup.velocity_scale();
    flow.set_equilibrium(|cell| {
        let [x, y, z] = grid.centre(cell);
        let eta = y - 1.0 - wall_y;
        let wall = (1.0 - eta * eta).max(0.0);
        // Use libm so the start-up field's bits do not depend on the platform.
        let u = 1.15 * bulk * (1.0 - libm::pow(eta.abs().min(1.0), 8.0)) + 2.0 * libm::sin(2.0 * kz * z) * libm::cos(kx * x) * wall;
        let v = 1.5 * wall * libm::cos(2.0 * kz * z) * libm::sin(3.0 * kx * x);
        let w = 1.5 * wall * eta * libm::sin(kx * x) * libm::cos(kz * z);
        (1.0, [u * to_lattice, v * to_lattice, w * to_lattice])
    });
}
