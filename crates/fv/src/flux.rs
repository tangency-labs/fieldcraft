//! Face operators: mass balance, convection, viscous stress, pressure and the filtered pressure-difference flux.
//!
//! Sources: Ferziger, Perić & Street 2020 (*Computational Methods for Fluid Dynamics*, 4th ed., doi
//! 10.1007/978-3-319-99693-6) §9.6–9.8: face values by linear interpolation, the split S = a d + (S − a d),
//! and corrected face gradients. Morinishi et al. 1998 (doi 10.1006/jcph.1998.5962) and Mahesh, Constantinescu
//! & Moin 2004 (doi 10.1016/j.jcp.2003.11.031): the convective flux that conserves kinetic energy.
//!
//! Each operator has an `_into` form that writes into the caller's slice; the plain name allocates and calls it.
//! Cell sums are cell-major: a cell evaluates its own faces' terms in face order.

use crate::geometry::{CELLS_PER_TASK, FACES_PER_TASK, NO_CELL, cell_sum, fill};
use crate::gradient::{DifferenceFit, LeastSquares};
use crate::mesh::Mesh;
use crate::vec3::{V3, add, dot, scale, sub};
use crate::{Error, Result};

type T3 = [[f64; 3]; 3];

/// Net mass outflow of each cell: Σ ±F_f.
pub fn net_outflow(mesh: &Mesh, flux: &[f64]) -> Result<Vec<f64>> {
    let mut out = vec![0.0; mesh.cells()];
    net_outflow_into(mesh, flux, &mut out)?;
    Ok(out)
}

/// [`net_outflow`] into `out`, one entry per cell.
pub fn net_outflow_into(mesh: &Mesh, flux: &[f64], out: &mut [f64]) -> Result<()> {
    check_len("flux", flux.len(), mesh.faces().len())?;
    check_len("net outflow", out.len(), mesh.cells())?;
    let g = mesh.geometry();
    fill(out, CELLS_PER_TASK, |c| cell_sum(g, c, |f| [flux[f]])[0]);
    Ok(())
}

/// Momentum carried out of each cell: Σ ±F_f ū_f, ū_f = ½(u_P + u_N) between cells (kinetic-energy-conserving
/// form) and boundary_u(f) on a boundary face.
pub fn convection(mesh: &Mesh, flux: &[f64], u: &[V3], boundary_u: &(dyn Fn(usize) -> V3 + Sync)) -> Result<Vec<V3>> {
    let mut out = vec![[0.0; 3]; mesh.cells()];
    convection_into(mesh, flux, u, boundary_u, &mut out)?;
    Ok(out)
}

/// [`convection`] into `out`, one entry per cell.
pub fn convection_into(mesh: &Mesh, flux: &[f64], u: &[V3], boundary_u: &(dyn Fn(usize) -> V3 + Sync), out: &mut [V3]) -> Result<()> {
    check_len("flux", flux.len(), mesh.faces().len())?;
    check_len("velocity", u.len(), mesh.cells())?;
    check_len("convection", out.len(), mesh.cells())?;
    let g = mesh.geometry();
    fill(out, CELLS_PER_TASK, |c| {
        cell_sum(g, c, |f| {
            let uf = match g.neighbour[f] {
                NO_CELL => boundary_u(f),
                n => scale(add(u[g.owner[f] as usize], u[n as usize]), 0.5),
            };
            scale(uf, flux[f])
        })
    });
    Ok(())
}

/// The viscous stress at each face, τ = μ(g + gᵀ) + (μ_b − 2μ/3) tr(g) I from the face gradient g.
/// Between cells: ḡ = λ g_P + (1−λ) g_N; g_i = ḡ_i + ((u_N,i − u_P,i − ḡ_i·d)/|d|²) d.
/// Boundary with Some(u_b): g_i = g_P,i + ((u_b,i − u_P,i − g_P,i·d)/|d|²) d. Boundary None: τ = 0.
pub fn face_stresses(
    mesh: &Mesh,
    mu: f64,
    mu_bulk: f64,
    u: &[V3],
    grad_u: &[T3],
    boundary_u: &(dyn Fn(usize) -> Option<V3> + Sync),
) -> Result<Vec<T3>> {
    let mut out = vec![[[0.0; 3]; 3]; mesh.faces().len()];
    face_stresses_into(mesh, mu, mu_bulk, u, grad_u, boundary_u, &mut out)?;
    Ok(out)
}

/// [`face_stresses`] into `out`, one entry per face.
pub fn face_stresses_into(
    mesh: &Mesh,
    mu: f64,
    mu_bulk: f64,
    u: &[V3],
    grad_u: &[T3],
    boundary_u: &(dyn Fn(usize) -> Option<V3> + Sync),
    out: &mut [T3],
) -> Result<()> {
    check_len("velocity", u.len(), mesh.cells())?;
    check_len("velocity gradient", grad_u.len(), mesh.cells())?;
    check_len("stresses", out.len(), mesh.faces().len())?;
    let g = mesh.geometry();
    fill(out, FACES_PER_TASK, |f| {
        let o = g.owner[f] as usize;
        let (gr, du) = match g.neighbour[f] {
            NO_CELL => return boundary_u(f).map_or([[0.0; 3]; 3], |ub| boundary_face_stress(mesh, mu, mu_bulk, f, u[o], &grad_u[o], ub)),
            n => {
                let n = n as usize;
                (blend_t(g.lambda[f], &grad_u[o], &grad_u[n]), sub(u[n], u[o]))
            }
        };
        stress(mu, mu_bulk, &correct_gradient(gr, g.delta[f], du, g.dd[f]))
    });
    Ok(())
}

/// The viscous stress of boundary face `f` that carries the velocity `ub`, from its owner's velocity and gradient.
pub fn boundary_face_stress(mesh: &Mesh, mu: f64, mu_bulk: f64, f: usize, u_owner: V3, grad_owner: &T3, ub: V3) -> T3 {
    let g = mesh.geometry();
    stress(mu, mu_bulk, &correct_gradient(*grad_owner, g.delta[f], sub(ub, u_owner), g.dd[f]))
}

/// The viscous stress of boundary face `f` on a slip wall, from its owner's velocity and gradient. A cell beside a plane of
/// symmetry has its mirror image across the face: in the mean of the two gradients the shears between the normal n and
/// the plane cancel, and the difference across the face gives ∂u_n/∂n = −u_n/h at the centre's distance h from the plane.
/// So the traction τ S has no part along the wall.
pub fn slip_face_stress(mesh: &Mesh, mu: f64, mu_bulk: f64, f: usize, u_owner: V3, grad_owner: &T3) -> T3 {
    let g = mesh.geometry();
    let s = g.area[f];
    let n = scale(s, 1.0 / dot(s, s).sqrt());
    let along = |v: V3| sub(v, scale(n, dot(v, n)));
    // P ∇u P with P = I − n nᵀ: first over the derivatives (each row), then over the components (each column).
    let rows = grad_owner.map(along);
    let normal_row = [0, 1, 2].map(|j| n[0] * rows[0][j] + n[1] * rows[1][j] + n[2] * rows[2][j]);
    let stretch = -dot(u_owner, n) / dot(g.delta[f], n);
    let grad = [0, 1, 2].map(|i| [0, 1, 2].map(|j| rows[i][j] - n[i] * normal_row[j] + stretch * n[i] * n[j]));
    stress(mu, mu_bulk, &grad)
}

/// Viscous force on each cell: Σ ±τ_f S_f (τ_f·S_f with (τ·S)_i = Σ_j τ_ij S_j).
pub fn viscous(mesh: &Mesh, stresses: &[T3]) -> Result<Vec<V3>> {
    let mut out = vec![[0.0; 3]; mesh.cells()];
    viscous_into(mesh, stresses, &mut out)?;
    Ok(out)
}

/// [`viscous`] into `out`, one entry per cell.
pub fn viscous_into(mesh: &Mesh, stresses: &[T3], out: &mut [V3]) -> Result<()> {
    check_len("stresses", stresses.len(), mesh.faces().len())?;
    check_len("viscous force", out.len(), mesh.cells())?;
    let g = mesh.geometry();
    fill(out, CELLS_PER_TASK, |c| cell_sum(g, c, |f| mat_vec(&stresses[f], g.area[f])));
    Ok(())
}

/// Share θ of the two linear extrapolations in a face pressure. With the transposed mass flux the explicit pressure
/// operator is (1 − s)(1 + θs)² + s² times the Helmholtz matrix's on a uniform grid, s = sin²(kh/2); θ = ½ removes its
/// first-order term.
pub const EXTRAPOLATION_SHARE: f64 = 0.5;

/// Pressure at each face: between cells the mean of the two linear extrapolations, weighted by θ (see
/// [`EXTRAPOLATION_SHARE`]): ½(p_P + p_N) + (θ/2)[g_P·(x_f − x_P) + g_N·(x_f − x_N')] with x_N' = x_P + d (exact for
/// linear p on uniform cells); boundary_p(f) on a boundary face.
pub fn face_pressure(mesh: &Mesh, p: &[f64], grad_p: &[V3], boundary_p: &(dyn Fn(usize) -> f64 + Sync)) -> Result<Vec<f64>> {
    let mut out = vec![0.0; mesh.faces().len()];
    face_pressure_into(mesh, p, grad_p, boundary_p, &mut out)?;
    Ok(out)
}

/// [`face_pressure`] into `out`, one entry per face.
pub fn face_pressure_into(mesh: &Mesh, p: &[f64], grad_p: &[V3], boundary_p: &(dyn Fn(usize) -> f64 + Sync), out: &mut [f64]) -> Result<()> {
    check_len("pressure", p.len(), mesh.cells())?;
    check_len("pressure gradient", grad_p.len(), mesh.cells())?;
    check_len("face pressure", out.len(), mesh.faces().len())?;
    let g = mesh.geometry();
    fill(out, FACES_PER_TASK, |f| match g.neighbour[f] {
        NO_CELL => boundary_p(f),
        n => {
            let o = g.owner[f] as usize;
            let n = n as usize;
            let mean = 0.5 * (p[o] + p[n]);
            let slope = dot(grad_p[o], g.to_face[f]) + dot(grad_p[n], g.to_face_from_neighbour[f]);
            mean + EXTRAPOLATION_SHARE * 0.5 * slope
        }
    });
    Ok(())
}

/// Σ ±p_f S_f per cell (the Green–Gauss pressure integral; its negative is the pressure force on the cell).
pub fn pressure_integral(mesh: &Mesh, face_p: &[f64]) -> Result<Vec<V3>> {
    let mut out = vec![[0.0; 3]; mesh.cells()];
    pressure_integral_into(mesh, face_p, &mut out)?;
    Ok(out)
}

/// [`pressure_integral`] into `out`, one entry per cell.
pub fn pressure_integral_into(mesh: &Mesh, face_p: &[f64], out: &mut [V3]) -> Result<()> {
    check_len("face pressure", face_p.len(), mesh.faces().len())?;
    check_len("pressure integral", out.len(), mesh.cells())?;
    let g = mesh.geometry();
    fill(out, CELLS_PER_TASK, |c| cell_sum(g, c, |f| scale(g.area[f], face_p[f])));
    Ok(())
}

/// The buffers of [`transposed_mass_flux_into`]: the cell moments, the cell β and the face weights, sized for a mesh.
pub struct TransposeScratch {
    moments: Vec<V3>,
    beta: Vec<V3>,
    weight: Vec<f64>,
}

impl TransposeScratch {
    pub fn new(mesh: &Mesh) -> TransposeScratch {
        TransposeScratch { moments: vec![[0.0; 3]; mesh.cells()], beta: vec![[0.0; 3]; mesh.cells()], weight: vec![0.0; mesh.faces().len()] }
    }
}

/// The mass flux whose divergence is the negative transpose of the Green–Gauss integral of [`face_pressure`]'s
/// pressures with `lsq`'s gradient: ½(v_P + v_N)·S plus the transposed fit of the moments
/// W_c = θ/2 Σ (x_f − x_c′) S_f·(v_P − v_N) + Σ_b d_b excess(b), θ = [`EXTRAPOLATION_SHARE`]. `excess(b)` is S_b·v_P minus
/// the prescribed flux on a boundary face whose pressure is extrapolated and whose flux is prescribed, times the share of
/// the extrapolation its pressure takes (1, or θ on a slip wall), and 0 on any other face.
/// A uniform v gives v·S. Written into `out`, one entry per face.
pub fn transposed_mass_flux_into(
    mesh: &Mesh,
    lsq: &LeastSquares,
    v: &[V3],
    excess: &(dyn Fn(usize) -> f64 + Sync),
    scratch: &mut TransposeScratch,
    out: &mut [f64],
) -> Result<()> {
    check_len("velocity", v.len(), mesh.cells())?;
    check_len("mass flux", out.len(), mesh.faces().len())?;
    check_len("moments", scratch.moments.len(), mesh.cells())?;
    let g = mesh.geometry();
    let TransposeScratch { moments, beta, weight } = scratch;
    fill(moments, CELLS_PER_TASK, |c| {
        let (faces, signs) = g.faces_of(c);
        let mut w = [0.0; 3];
        for (&f, &sign) in faces.iter().zip(signs) {
            let f = f as usize;
            if sign == 0.0 {
                continue;
            }
            match g.neighbour[f] {
                NO_CELL => w = add(w, scale(g.delta[f], excess(f))),
                n => {
                    // c's centre as seen across the face: x_f − x_P for the owner, x_f − x_N' for the neighbour.
                    let beside = if sign > 0.0 { g.to_face[f] } else { g.to_face_from_neighbour[f] };
                    let jump = dot(g.area[f], sub(v[g.owner[f] as usize], v[n as usize]));
                    w = add(w, scale(beside, EXTRAPOLATION_SHARE * 0.5 * jump));
                }
            }
        }
        w
    });
    lsq.transpose_into(mesh, moments, beta, weight)?;
    fill(out, FACES_PER_TASK, |f| {
        let o = g.owner[f] as usize;
        let mid = match g.neighbour[f] {
            NO_CELL => dot(g.area[f], v[o]),
            n if n as usize == o => dot(g.area[f], v[o]),
            n => 0.5 * dot(g.area[f], add(v[o], v[n as usize])),
        };
        mid + weight[f]
    });
    Ok(())
}

/// (λ v_P + (1−λ) v_N)·S_f per face; boundary_v(f)·S_f on a boundary face.
pub fn face_normal(mesh: &Mesh, v: &[V3], boundary_v: &(dyn Fn(usize) -> V3 + Sync)) -> Result<Vec<f64>> {
    let mut out = vec![0.0; mesh.faces().len()];
    face_normal_into(mesh, v, boundary_v, &mut out)?;
    Ok(out)
}

/// [`face_normal`] into `out`, one entry per face.
pub fn face_normal_into(mesh: &Mesh, v: &[V3], boundary_v: &(dyn Fn(usize) -> V3 + Sync), out: &mut [f64]) -> Result<()> {
    check_len("velocity", v.len(), mesh.cells())?;
    check_len("face normal", out.len(), mesh.faces().len())?;
    let g = mesh.geometry();
    fill(out, FACES_PER_TASK, |f| {
        let vf = match g.neighbour[f] {
            NO_CELL => boundary_v(f),
            n => blend_v(g.lambda[f], v[g.owner[f] as usize], v[n as usize]),
        };
        dot(vf, g.area[f])
    });
    Ok(())
}

/// Work arrays of [`filtered_difference_flux_into`], sized for one mesh.
pub struct FilterScratch {
    r: Vec<f64>,
    next: Vec<f64>,
    g: Vec<V3>,
}

impl FilterScratch {
    /// Work arrays for `mesh`: two face arrays and one cell gradient array.
    pub fn new(mesh: &Mesh) -> FilterScratch {
        FilterScratch { r: vec![0.0; mesh.faces().len()], next: vec![0.0; mesh.faces().len()], g: vec![[0.0; 3]; mesh.cells()] }
    }
}

/// a_f (I − P)^order r_f per face: the part of each face's pressure difference r_f (p_N − p_P between cells,
/// p_b − p_P on a boundary face the fit carries, with p_b = boundary_p(f); 0 elsewhere) that the two cells'
/// fit P does not explain, times the two-point coefficient. One pass r ← (I − P) r refits the differences.
pub fn filtered_difference_flux(
    mesh: &Mesh,
    fit: &DifferenceFit,
    p: &[f64],
    boundary_p: &(dyn Fn(usize) -> f64 + Sync),
    order: usize,
) -> Result<Vec<f64>> {
    let mut scratch = FilterScratch::new(mesh);
    let mut out = vec![0.0; mesh.faces().len()];
    filtered_difference_flux_into(mesh, fit, p, boundary_p, order, &mut scratch, &mut out)?;
    Ok(out)
}

/// [`filtered_difference_flux`] into `out`, one entry per face, with the work arrays in `scratch`.
pub fn filtered_difference_flux_into(
    mesh: &Mesh,
    fit: &DifferenceFit,
    p: &[f64],
    boundary_p: &(dyn Fn(usize) -> f64 + Sync),
    order: usize,
    scratch: &mut FilterScratch,
    out: &mut [f64],
) -> Result<()> {
    check_len("pressure", p.len(), mesh.cells())?;
    check_len("filter scratch", scratch.r.len(), mesh.faces().len())?;
    check_len("filter scratch", scratch.next.len(), mesh.faces().len())?;
    check_len("filter scratch", scratch.g.len(), mesh.cells())?;
    check_len("filtered flux", out.len(), mesh.faces().len())?;
    let g = mesh.geometry();
    let FilterScratch { r, next, g: grad } = scratch;
    fill(r, FACES_PER_TASK, |f| {
        let o = g.owner[f] as usize;
        match g.neighbour[f] {
            n if n == g.owner[f] => 0.0,
            NO_CELL if fit.includes_patch(g.patch[f]) => boundary_p(f) - p[o],
            NO_CELL => 0.0,
            n => p[n as usize] - p[o],
        }
    });
    for _ in 0..order {
        fit.gradient_into(mesh, r.as_slice(), grad.as_mut_slice())?;
        let (rv, gv) = (r.as_slice(), grad.as_slice());
        fill(next, FACES_PER_TASK, |f| {
            let o = g.owner[f] as usize;
            let rf = rv[f];
            match g.neighbour[f] {
                n if n == g.owner[f] => 0.0,
                NO_CELL if fit.includes_patch(g.patch[f]) => rf - dot(gv[o], g.delta[f]),
                NO_CELL => 0.0,
                n => rf - 0.5 * dot(add(gv[o], gv[n as usize]), g.delta[f]),
            }
        });
        std::mem::swap(r, next);
    }
    let rv = r.as_slice();
    fill(out, FACES_PER_TASK, |f| g.coeff[f] * rv[f]);
    Ok(())
}

/// (T v)_i = Σ_j T_ij v_j.
fn mat_vec(t: &T3, v: V3) -> V3 {
    [dot(t[0], v), dot(t[1], v), dot(t[2], v)]
}

fn blend_v(lambda: f64, a: V3, b: V3) -> V3 {
    add(scale(a, lambda), scale(b, 1.0 - lambda))
}

fn blend_t(lambda: f64, a: &T3, b: &T3) -> T3 {
    [blend_v(lambda, a[0], b[0]), blend_v(lambda, a[1], b[1]), blend_v(lambda, a[2], b[2])]
}

fn check_len(what: &str, got: usize, want: usize) -> Result<()> {
    if got == want { Ok(()) } else { Err(Error::Invalid(format!("{what} has {got} entries; the mesh needs {want}"))) }
}

/// The stress of a face gradient: τ = μ(g + gᵀ) + (μ_b − 2μ/3) tr(g) I (Stokes' hypothesis fixes the 2/3).
fn stress(mu: f64, mu_bulk: f64, g: &T3) -> T3 {
    let tr = g[0][0] + g[1][1] + g[2][2];
    let bulk = mu_bulk - 2.0 * mu / 3.0;
    let mut t = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            t[i][j] = mu * (g[i][j] + g[j][i]);
        }
        t[i][i] += bulk * tr;
    }
    t
}

/// Corrects each row of a face gradient along the face's delta so that its difference matches `du`:
/// g_i + ((du_i − g_i·d)/|d|²) d, with dd = |d|² stored per face. Rows are independent; the result is exact
/// for a gradient consistent with du.
fn correct_gradient(mut g: T3, d: V3, du: V3, dd: f64) -> T3 {
    for i in 0..3 {
        let c = (du[i] - dot(g[i], d)) / dd;
        g[i] = add(g[i], scale(d, c));
    }
    g
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gradient::DifferenceFit;
    use crate::mesh::Side;
    use crate::testing::{jittered_box, mesh_of};
    use fieldcraft_mesh::block::Block;
    use fieldcraft_model::ElementKind;

    const MU: f64 = 1.7e-3;
    const MU_BULK: f64 = 0.9e-3;

    /// A slip wall's traction is normal to it for any velocity and gradient, and its normal part is
    /// 2μ ∂u_n/∂n + (μ_b − 2μ/3) ∇·u with ∂u_n/∂n = −u_n/h.
    #[test]
    fn a_slip_face_has_no_tangential_traction() {
        let mesh = mesh_of(&block_of(ElementKind::Hex8, SIZE, DIVISIONS, |x| mat_vec(&AFFINE, x)), &[]);
        let grad = [[0.3, -1.1, 0.7], [2.0, 0.4, -0.6], [-0.9, 1.3, 0.8]];
        let u = [0.7, -0.4, 1.2];
        let g = mesh.geometry();
        let mut checked = 0;
        for f in (0..mesh.faces().len()).filter(|&f| g.neighbour[f] == NO_CELL) {
            let s = g.area[f];
            let n = scale(s, 1.0 / dot(s, s).sqrt());
            let traction = mat_vec(&slip_face_stress(&mesh, MU, MU_BULK, f, u, &grad), n);
            let normal = dot(traction, n);
            let along = sub(traction, scale(n, normal));
            assert!(dot(along, along).sqrt() < 1e-15, "face {f}: tangential traction {along:?}");
            let stretch = -dot(u, n) / dot(g.delta[f], n);
            let in_plane = grad[0][0] + grad[1][1] + grad[2][2] - dot(n, mat_vec(&grad, n));
            let want = 2.0 * MU * stretch + (MU_BULK - 2.0 * MU / 3.0) * (in_plane + stretch);
            assert!((normal - want).abs() < 1e-14, "face {f}: normal traction {normal:e}, want {want:e}");
            checked += 1;
        }
        assert_eq!(checked, 2 * (6 * 5 + 5 * 4 + 4 * 6));
    }

    /// The oblique map of the affine test meshes: every face planar, every cell skewed.
    const AFFINE: T3 = [[1.0, 0.3, 0.1], [0.2, 1.0, -0.25], [0.0, 0.15, 1.0]];
    /// Size of the random and affine test blocks, in unit cells.
    const SIZE: V3 = [6.0, 5.0, 4.0];
    const DIVISIONS: [usize; 3] = [6, 5, 4];

    fn block_of(kind: ElementKind, size: V3, divisions: [usize; 3], map: impl Fn(V3) -> V3) -> Block {
        let [sx, sy, sz] = size;
        let corners = [[0.0, 0.0, 0.0], [sx, 0.0, 0.0], [sx, sy, 0.0], [0.0, sy, 0.0], [0.0, 0.0, sz], [sx, 0.0, sz], [sx, sy, sz], [0.0, sy, sz]];
        Block { kind, corners: corners.map(map), divisions, bias: [1.0; 3], curves: Vec::new() }
    }

    /// A block of unit cells whose interior points move by up to 0.2 cell (faces not planar).
    fn random_mesh(kind: ElementKind) -> Mesh {
        jittered_box(kind, SIZE, DIVISIONS, 0.2)
    }

    fn affine_mesh(kind: ElementKind) -> Mesh {
        mesh_of(&block_of(kind, SIZE, DIVISIONS, |p| mat_vec(&AFFINE, p)), &[])
    }

    fn uniform_box(n: usize) -> Mesh {
        mesh_of(&block_of(ElementKind::Hex8, [n as f64; 3], [n; 3], |p| p), &[])
    }

    fn lin(x: V3) -> f64 {
        3.0 + x[0] - 2.0 * x[1] + 4.0 * x[2]
    }

    #[test]
    fn uniform_stream_has_no_net_flux_or_convection() {
        let uu = [0.3, -0.2, 0.1];
        for kind in [ElementKind::Hex8, ElementKind::Wedge6] {
            let m = random_mesh(kind);
            let flux: Vec<f64> = m.faces().iter().map(|f| 1.2 * dot(uu, f.area)).collect();
            let u = vec![uu; m.cells()];
            let bu = |_: usize| uu;
            let net = net_outflow(&m, &flux).expect("net outflow");
            let conv = convection(&m, &flux, &u, &bu).expect("convection");
            for c in 0..m.cells() {
                assert!(net[c].abs() <= 1e-12, "cell {c} net {}", net[c]);
                for k in 0..3 {
                    assert!(conv[c][k].abs() <= 1e-12, "cell {c} convection {:?}", conv[c]);
                }
            }
        }
    }

    #[test]
    fn linear_velocity_has_no_viscous_force() {
        let b = [[0.5, 0.2, -0.1], [0.3, -0.4, 0.25], [0.1, 0.6, 0.2]];
        for kind in [ElementKind::Hex8, ElementKind::Wedge6] {
            let m = affine_mesh(kind);
            let u: Vec<V3> = m.centres().iter().map(|&x| mat_vec(&b, x)).collect();
            let grads = vec![b; m.cells()];
            let bu = |f: usize| Some(mat_vec(&b, m.faces()[f].centre));
            let stresses = face_stresses(&m, MU, MU_BULK, &u, &grads, &bu).expect("stresses");
            let force = viscous(&m, &stresses).expect("viscous");
            for (c, fv) in force.iter().enumerate() {
                for k in 0..3 {
                    assert!(fv[k].abs() <= 1e-12 * MU, "cell {c} force {fv:?}");
                }
            }
        }
    }

    #[test]
    fn quadratic_velocity_viscous_force_is_exact_inside() {
        let m = uniform_box(8);
        let u: Vec<V3> = m.centres().iter().map(|c| [c[1] * c[1], 0.0, 0.0]).collect();
        let grads: Vec<T3> = m.centres().iter().map(|c| [[0.0, 2.0 * c[1], 0.0], [0.0; 3], [0.0; 3]]).collect();
        let bu = |f: usize| Some([m.faces()[f].centre[1].powi(2), 0.0, 0.0]);
        let stresses = face_stresses(&m, MU, MU_BULK, &u, &grads, &bu).expect("stresses");
        let force = viscous(&m, &stresses).expect("viscous");
        let mut interior = 0;
        for c in 0..m.cells() {
            let boundary = m.faces_of(c).iter().any(|&f| matches!(m.faces()[f as usize].side, Side::Patch(_)));
            if boundary {
                continue;
            }
            interior += 1;
            let want = 2.0 * MU * m.volumes()[c];
            assert!((force[c][0] - want).abs() <= 1e-10 * want, "cell {c} force {:?}", force[c]);
            assert!(force[c][1].abs() <= 1e-10 * want && force[c][2].abs() <= 1e-10 * want, "cell {c} force {:?}", force[c]);
        }
        assert_eq!(interior, 216);
    }

    #[test]
    fn filtered_difference_of_linear_pressure_is_zero() {
        let fit_include = [true; 6];
        for kind in [ElementKind::Hex8, ElementKind::Wedge6] {
            let m = random_mesh(kind);
            let fit = DifferenceFit::new(&m, &fit_include, &[false; 6]).expect("fit");
            let p: Vec<f64> = m.centres().iter().map(|&x| lin(x)).collect();
            let bp = |f: usize| lin(m.faces()[f].centre);
            let flux = filtered_difference_flux(&m, &fit, &p, &bp, 2).expect("filtered flux");
            for (f, q) in flux.iter().enumerate() {
                let a = m.faces()[f].coeff;
                assert!(q.abs() <= 1e-12 * a, "face {f}: {q}");
            }
        }
    }

    #[test]
    fn face_pressure_is_exact_for_linear_pressure() {
        let grad = [1.0, -2.0, 4.0];
        let m = affine_mesh(ElementKind::Hex8);
        let p: Vec<f64> = m.centres().iter().map(|&x| lin(x)).collect();
        let gp = vec![grad; m.cells()];
        let bp = |f: usize| lin(m.faces()[f].centre);
        let fp = face_pressure(&m, &p, &gp, &bp).expect("face pressure");
        for (f, &v) in fp.iter().enumerate() {
            assert!((v - lin(m.faces()[f].centre)).abs() <= 1e-12, "face {f}: {v}");
        }
    }

    #[test]
    fn pressure_integral_is_gradient_times_volume_on_affine_cells() {
        let grad = [1.0, -2.0, 4.0];
        let m = affine_mesh(ElementKind::Hex8);
        let p: Vec<f64> = m.centres().iter().map(|&x| lin(x)).collect();
        let gp = vec![grad; m.cells()];
        let bp = |f: usize| lin(m.faces()[f].centre);
        let fp = face_pressure(&m, &p, &gp, &bp).expect("face pressure");
        let pi = pressure_integral(&m, &fp).expect("pressure integral");
        for c in 0..m.cells() {
            let v = m.volumes()[c];
            for k in 0..3 {
                let want = grad[k] * v;
                assert!((pi[c][k] - want).abs() <= 1e-12 * 4.5 * v, "cell {c}: {:?} vs {want}", pi[c]);
            }
        }
    }

    #[test]
    fn face_normal_of_a_linear_field_interpolates_at_the_face() {
        let m = uniform_box(4);
        let v = |x: V3| [x[0] + 2.0 * x[1], 3.0 - x[2], 0.5 * x[2] - x[0]];
        let vc: Vec<V3> = m.centres().iter().map(|&x| v(x)).collect();
        let bv = |f: usize| v(m.faces()[f].centre);
        let fnv = face_normal(&m, &vc, &bv).expect("face normal");
        for (f, &q) in fnv.iter().enumerate() {
            let face = m.faces()[f];
            let want = dot(v(face.centre), face.area);
            assert!((q - want).abs() <= 1e-12, "face {f}: {q} vs {want}");
        }
    }

    /// A uniform velocity gives v·S on every face, with no excess.
    #[test]
    fn uniform_velocity_gives_its_face_flux() {
        let m = random_mesh(ElementKind::Hex8);
        let fit = LeastSquares::new(&m, &[true; 6]).expect("fit");
        let v = [0.4, -1.1, 0.7];
        let vc = vec![v; m.cells()];
        let mut flux = vec![0.0; m.faces().len()];
        transposed_mass_flux_into(&m, &fit, &vc, &|_| 0.0, &mut TransposeScratch::new(&m), &mut flux).expect("flux");
        for (f, face) in m.faces().iter().enumerate() {
            let want = dot(v, face.area);
            assert!((flux[f] - want).abs() <= 1e-12 * want.abs().max(1.0), "face {f}: {} vs {want}", flux[f]);
        }
    }

    /// On a uniform box an interior x face carries the exact face value of a linear v and of v = x² (θ = ½ removes the
    /// quadratic correction: W_c = −¼ per cell, β = −⅛, t = −¼, and ½(v_P + v_N) = x_f² + ¼).
    #[test]
    fn interior_faces_of_a_uniform_box_are_exact_for_linear_and_quadratic_velocity() {
        let m = uniform_box(8);
        let fit = LeastSquares::new(&m, &[true; 6]).expect("fit");
        let linear: Vec<V3> = m.centres().iter().map(|x| [x[0], 0.0, 0.0]).collect();
        let quadratic: Vec<V3> = m.centres().iter().map(|x| [x[0] * x[0], 0.0, 0.0]).collect();
        let mut flux_lin = vec![0.0; m.faces().len()];
        let mut flux_quad = vec![0.0; m.faces().len()];
        transposed_mass_flux_into(&m, &fit, &linear, &|_| 0.0, &mut TransposeScratch::new(&m), &mut flux_lin).expect("flux");
        transposed_mass_flux_into(&m, &fit, &quadratic, &|_| 0.0, &mut TransposeScratch::new(&m), &mut flux_quad).expect("flux");
        let mut checked = 0;
        for (f, face) in m.faces().iter().enumerate() {
            let Some(_) = face.neighbour() else { continue };
            let xo = m.centres()[face.owner as usize][0];
            if face.is_self_periodic() || face.area[0].abs() < 0.5 || xo < 1.5 || xo > 5.5 {
                continue;
            }
            let xf = face.centre[0];
            let want_lin = face.area[0] * xf;
            let want_quad = face.area[0] * xf * xf;
            assert!((flux_lin[f] - want_lin).abs() <= 1e-12 * want_lin.abs(), "linear face {f}: {} vs {want_lin}", flux_lin[f]);
            assert!((flux_quad[f] - want_quad).abs() <= 1e-12 * want_quad.abs(), "quadratic face {f}: {} vs {want_quad}", flux_quad[f]);
            checked += 1;
        }
        assert!(checked > 0);
    }

    #[test]
    fn lengths_are_checked() {
        let m = random_mesh(ElementKind::Hex8);
        let n = m.cells();
        let nf = m.faces().len();
        let none_v = |_: usize| -> Option<V3> { None };
        let none_p = |_: usize| f64::NAN;
        let vb = |_: usize| -> V3 { [0.0; 3] };
        let pb = |_: usize| -> f64 { 0.0 };
        assert!(net_outflow(&m, &[]).is_err());
        assert!(convection(&m, &vec![0.0; nf], &vec![[0.0; 3]; n - 1], &vb).is_err());
        assert!(face_stresses(&m, MU, MU_BULK, &vec![[0.0; 3]; n], &vec![[[0.0; 3]; 3]; n - 1], &none_v).is_err());
        assert!(viscous(&m, &[]).is_err());
        assert!(face_pressure(&m, &vec![0.0; n - 1], &vec![[0.0; 3]; n], &pb).is_err());
        assert!(pressure_integral(&m, &[]).is_err());
        assert!(face_normal(&m, &vec![[0.0; 3]; n - 1], &vb).is_err());
        let fit = DifferenceFit::new(&m, &[true; 6], &[false; 6]).expect("fit");
        assert!(filtered_difference_flux(&m, &fit, &vec![0.0; n - 1], &none_p, 2).is_err());
    }
}
