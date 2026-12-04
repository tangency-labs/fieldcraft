//! The rounding-error bound of one step against the CPU step, for a unit round-off `unit`.
#![allow(dead_code)]

use fieldcraft_fv::boundary::Boundaries;
use fieldcraft_fv::flux;
use fieldcraft_fv::gradient::LeastSquares;
use fieldcraft_fv::mesh::{Mesh, Side};
use fieldcraft_fv::step::{Fluid, State, VISCOUS_NUMBER_LIMIT};
use fieldcraft_fv_gpu::Result;

/// Roundings of a least-squares gradient over `n` stencil points: 3 per term (difference, weight, direction), the
/// n − 1 of the sum (`num.rs`' rule), 5 of the 3×3 product. n = 6 gives 13.
pub fn gradient_roundings(n: usize) -> f64 {
    3.0 + n.saturating_sub(1) as f64 + 5.0
}
/// Roundings on the longest path of the momentum besides the gradient: blend 3, correction 9, stress 6,
/// τ·S 5, cell sum 5, convection 10 (2 division, 2 mean, 1 product, 5 sum), AB2 and geometry 7.
const N_M_REST: f64 = 3.0 + 9.0 + 6.0 + 5.0 + 5.0 + 10.0 + 7.0;
/// Roundings of the Helmholtz right side: blend 3, dot 5, filter subtraction 1, λ and S 2, sum of 12 11, 2/Δt 1, mass term 2.
pub const N_B: f64 = 3.0 + 5.0 + 1.0 + 2.0 + 11.0 + 1.0 + 2.0;
/// Roundings of the density update.
pub const N_R: f64 = 3.0;
/// Roundings of the pressure gradient besides the least squares: face offset 9, S product and sum 7, 1/V and Δt 2.
const N_G_REST: f64 = 9.0 + 7.0 + 2.0;
/// The two-point part's velocity difference over both time levels of AB2.
const DIFFERENCE_FACTOR: f64 = 8.0;

fn internal(what: String) -> fieldcraft_fv_gpu::Error {
    fieldcraft_fv_gpu::Error::Fv(fieldcraft_fv::Error::Internal(what))
}

/// ‖p ↦ Green–Gauss gradient‖_∞ of the mesh: the largest row sum of magnitudes, over the three components.
pub fn gradient_norm(mesh: &Mesh, boundaries: &Boundaries) -> Result<f64> {
    let n = mesh.cells();
    let fit = LeastSquares::new(mesh, &boundaries.density_given())?;
    let volumes = mesh.volumes();
    let mut rows = vec![[0.0f64; 3]; n];
    let mut p = vec![[0.0f64; 1]; n];
    for j in 0..n {
        p.iter_mut().for_each(|x| x[0] = 0.0);
        p[j][0] = 1.0;
        let g: Vec<[f64; 3]> = fit.gradient(mesh, &p, &|_| [0.0])?.into_iter().map(|g| g[0]).collect();
        let pv: Vec<f64> = p.iter().map(|x| x[0]).collect();
        let outflow = |f: usize| boundaries.at_face(mesh, f).and_then(|c| c.pressure());
        let face = flux::face_pressure(mesh, &pv, &g, &|f| match outflow(f) {
            Some(_) => 0.0,
            None => {
                let face = mesh.faces().get(f);
                let o = face.map_or(0, |x| x.owner as usize);
                let d = face.map_or([0.0; 3], |x| x.delta);
                let (pg, po) = (g.get(o).copied().unwrap_or([0.0; 3]), pv.get(o).copied().unwrap_or(0.0));
                po + pg[0] * d[0] + pg[1] * d[1] + pg[2] * d[2]
            }
        })?;
        let q = flux::pressure_integral(mesh, &face)?;
        for (c, row) in rows.iter_mut().enumerate() {
            let v = volumes.get(c).copied().ok_or_else(|| internal(format!("cell {c} has no volume")))?;
            for (i, r) in row.iter_mut().enumerate() {
                *r += q.get(c).map_or(0.0, |x| x[i].abs()) / v;
            }
        }
    }
    Ok(rows.iter().flatten().fold(0.0, |a, &b| a.max(b)))
}

/// The most points one cell's least-squares stencil sums over the density and velocity fits: its faces (a
/// self-periodic face gives two points, an excluded boundary face none) and vertex points.
pub fn max_stencil(mesh: &Mesh, boundaries: &Boundaries) -> Result<usize> {
    let mut most = 0;
    for include in [boundaries.density_given(), boundaries.velocity_given()] {
        let fit = LeastSquares::new(mesh, &include)?;
        for c in 0..mesh.cells() {
            let mut points = fit.extra(c).0.len();
            for &f in mesh.faces_of(c) {
                let Some(face) = mesh.faces().get(f as usize) else { continue };
                points += match face.side {
                    _ if face.is_self_periodic() => 2,
                    Side::Patch(p) => usize::from(include.get(usize::from(p)).copied().unwrap_or(false)),
                    Side::Cell { .. } => 1,
                };
            }
            most = most.max(points);
        }
    }
    Ok(most)
}

/// (ε_ρ, ε_m) of one step from the CPU states before and after it.
#[allow(clippy::too_many_arguments)]
pub fn step_errors(
    unit: f64,
    mesh: &Mesh,
    fluid: &Fluid,
    dt: f64,
    viscous_dt: f64,
    k_grad: f64,
    stencil: usize,
    before: &State,
    after: &State,
    delta_s: f64,
) -> (f64, f64) {
    let (rho_ref, c2) = (fluid.density, fluid.sound_speed * fluid.sound_speed);
    let n = mesh.cells();
    // |m| per cell and component: the larger of the two states'.
    let mag: Vec<[f64; 3]> = (0..n)
        .map(|c| {
            let (a, b) = (before.momentum.get(c).copied().unwrap_or([0.0; 3]), after.momentum.get(c).copied().unwrap_or([0.0; 3]));
            [a[0].abs().max(b[0].abs()), a[1].abs().max(b[1].abs()), a[2].abs().max(b[2].abs())]
        })
        .collect();
    let m_max = crate::fv_common::max_abs(mag.iter().flatten().copied());
    let rho_prime = |s: &State| crate::fv_common::max_abs(s.density.iter().map(|r| r - rho_ref));
    let rho_prime_max = rho_prime(before).max(rho_prime(after));
    let drho_max = crate::fv_common::max_abs(before.density.iter().zip(&after.density).map(|(x, y)| c2 * (y - x)));
    let p_max = c2 * rho_prime_max + drho_max;
    let u_max = crate::fv_common::max_abs((0..n).map(|c| {
        let rho = before.density.get(c).copied().unwrap_or(rho_ref).min(after.density.get(c).copied().unwrap_or(rho_ref));
        crate::fv_common::max_abs(mag[c].iter().copied()) / rho
    }));

    let volumes = mesh.volumes();
    let mut c_hat = 0.0f64;
    for c in 0..n {
        let mut sum = 0.0;
        for &f in mesh.faces_of(c) {
            let Some(face) = mesh.faces().get(f as usize) else { continue };
            if face.is_self_periodic() {
                continue;
            }
            let (own, other) = (face.owner as usize, face.neighbour());
            let mut phi = 0.0;
            for k in 0..3 {
                let m = mag.get(own).map_or(0.0, |x| x[k]) + other.map_or(0.0, |o| mag.get(o).map_or(0.0, |x| x[k]));
                phi += m * face.area[k].abs();
            }
            sum += phi;
        }
        c_hat = c_hat.max(dt * sum / (rho_ref * volumes.get(c).copied().unwrap_or(f64::INFINITY)));
    }
    let v_hat = if viscous_dt.is_finite() { VISCOUS_NUMBER_LIMIT * dt / viscous_dt } else { 0.0 };

    let (n_m, n_g) = (gradient_roundings(stencil) + N_M_REST, gradient_roundings(stencil) + N_G_REST);
    let eps_rho = unit * ((N_B + n_m) * rho_ref * c_hat + N_R * rho_prime_max) + delta_s / c2;
    let eps_m = n_m * unit * (m_max + rho_ref * u_max * (c_hat + DIFFERENCE_FACTOR * v_hat)) + dt * k_grad * (c2 * eps_rho + n_g * unit * p_max);
    (eps_rho, eps_m)
}
