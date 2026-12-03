//! Face operators: mass balance, convection, viscous stress, pressure and the filtered pressure-difference flux.
//!
//! Sources: Ferziger, Perić & Street 2020 (*Computational Methods for Fluid Dynamics*, 4th ed., doi
//! 10.1007/978-3-319-99693-6) §9.6–9.8: face values by linear interpolation, the split S = a d + (S − a d),
//! and corrected face gradients. Morinishi et al. 1998 (doi 10.1006/jcph.1998.5962) and Mahesh, Constantinescu
//! & Moin 2004 (doi 10.1016/j.jcp.2003.11.031): the convective flux that conserves kinetic energy.

use fieldcraft_parallel::map_grained;

use crate::gradient::DifferenceFit;
use crate::mesh::{Face, Mesh};
use crate::vec3::{V3, add, dot, scale, sub};
use crate::{Error, Result};

type T3 = [[f64; 3]; 3];

/// Faces per parallel task (a fixed partition: results do not depend on the thread count).
const FACES_PER_TASK: usize = 4096;
/// Cells per parallel task (a fixed partition: results do not depend on the thread count).
const CELLS_PER_TASK: usize = 1024;

/// Net mass outflow of each cell: Σ ±F_f.
pub fn net_outflow(mesh: &Mesh, flux: &[f64]) -> Result<Vec<f64>> {
    check_len("flux", flux.len(), mesh.faces().len())?;
    let q: Vec<[f64; 1]> = flux.iter().map(|&f| [f]).collect();
    Ok(gather(mesh, &q)?.into_iter().map(|s| s[0]).collect())
}

/// Momentum carried out of each cell: Σ ±F_f ū_f, ū_f = ½(u_P + u_N) between cells (kinetic-energy-conserving
/// form) and boundary_u(f) on a boundary face.
pub fn convection(mesh: &Mesh, flux: &[f64], u: &[V3], boundary_u: &(dyn Fn(usize) -> V3 + Sync)) -> Result<Vec<V3>> {
    check_len("flux", flux.len(), mesh.faces().len())?;
    check_len("velocity", u.len(), mesh.cells())?;
    let q = per_face(mesh, |f| {
        let face = face_of(mesh, f)?;
        let uf = match face.neighbour() {
            Some(n) => scale(add(at(u, face.owner as usize)?, at(u, n)?), 0.5),
            None => boundary_u(f),
        };
        Ok(scale(uf, at(flux, f)?))
    })?;
    gather(mesh, &q)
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
    check_len("velocity", u.len(), mesh.cells())?;
    check_len("velocity gradient", grad_u.len(), mesh.cells())?;
    per_face(mesh, |f| {
        let face = face_of(mesh, f)?;
        let o = face.owner as usize;
        let (g, du) = match face.neighbour() {
            Some(n) => (blend_t(face.lambda, &at(grad_u, o)?, &at(grad_u, n)?), sub(at(u, n)?, at(u, o)?)),
            None => match boundary_u(f) {
                Some(ub) => (at(grad_u, o)?, sub(ub, at(u, o)?)),
                None => return Ok([[0.0; 3]; 3]),
            },
        };
        Ok(stress(mu, mu_bulk, &correct_gradient(g, face.delta, du)?))
    })
}

/// Viscous force on each cell: Σ ±τ_f S_f (τ_f·S_f with (τ·S)_i = Σ_j τ_ij S_j).
pub fn viscous(mesh: &Mesh, stresses: &[T3]) -> Result<Vec<V3>> {
    check_len("stresses", stresses.len(), mesh.faces().len())?;
    let q = per_face(mesh, |f| Ok(mat_vec(&at(stresses, f)?, face_of(mesh, f)?.area)))?;
    gather(mesh, &q)
}

/// Pressure at each face: between cells the mean of the two linear extrapolations,
/// ½[(p_P + g_P·(x_f − x_P)) + (p_N + g_N·(x_f − x_N'))] with x_N' = x_P + d (exact for linear p);
/// boundary_p(f) on a boundary face.
pub fn face_pressure(mesh: &Mesh, p: &[f64], grad_p: &[V3], boundary_p: &(dyn Fn(usize) -> f64 + Sync)) -> Result<Vec<f64>> {
    check_len("pressure", p.len(), mesh.cells())?;
    check_len("pressure gradient", grad_p.len(), mesh.cells())?;
    per_face(mesh, |f| {
        let face = face_of(mesh, f)?;
        let o = face.owner as usize;
        match face.neighbour() {
            Some(n) => {
                let xp = at(mesh.centres(), o)?;
                let to_p = sub(face.centre, xp);
                let to_n = sub(face.centre, add(xp, face.delta));
                let from_p = at(p, o)? + dot(at(grad_p, o)?, to_p);
                let from_n = at(p, n)? + dot(at(grad_p, n)?, to_n);
                Ok(0.5 * (from_p + from_n))
            }
            None => Ok(boundary_p(f)),
        }
    })
}

/// Σ ±p_f S_f per cell (the Green–Gauss pressure integral; its negative is the pressure force on the cell).
pub fn pressure_integral(mesh: &Mesh, face_p: &[f64]) -> Result<Vec<V3>> {
    check_len("face pressure", face_p.len(), mesh.faces().len())?;
    let q = per_face(mesh, |f| Ok(scale(face_of(mesh, f)?.area, at(face_p, f)?)))?;
    gather(mesh, &q)
}

/// (λ v_P + (1−λ) v_N)·S_f per face; boundary_v(f)·S_f on a boundary face.
pub fn face_normal(mesh: &Mesh, v: &[V3], boundary_v: &(dyn Fn(usize) -> V3 + Sync)) -> Result<Vec<f64>> {
    check_len("velocity", v.len(), mesh.cells())?;
    per_face(mesh, |f| {
        let face = face_of(mesh, f)?;
        let vf = match face.neighbour() {
            Some(n) => blend_v(face.lambda, at(v, face.owner as usize)?, at(v, n)?),
            None => boundary_v(f),
        };
        Ok(dot(vf, face.area))
    })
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
    check_len("pressure", p.len(), mesh.cells())?;
    let mut r = per_face(mesh, |f| {
        let face = face_of(mesh, f)?;
        let o = face.owner as usize;
        match face.neighbour() {
            _ if face.is_self_periodic() => Ok(0.0),
            Some(n) => Ok(at(p, n)? - at(p, o)?),
            None if fit.carries(mesh, f) => Ok(boundary_p(f) - at(p, o)?),
            None => Ok(0.0),
        }
    })?;
    for _ in 0..order {
        let g = fit.gradient(mesh, &r)?;
        let next = per_face(mesh, |f| {
            let face = face_of(mesh, f)?;
            let o = face.owner as usize;
            let rf = at(&r, f)?;
            match face.neighbour() {
                _ if face.is_self_periodic() => Ok(0.0),
                Some(n) => Ok(rf - 0.5 * dot(add(at(&g, o)?, at(&g, n)?), face.delta)),
                None if fit.carries(mesh, f) => Ok(rf - dot(at(&g, o)?, face.delta)),
                None => Ok(0.0),
            }
        })?;
        r = next;
    }
    per_face(mesh, |f| Ok(face_of(mesh, f)?.coeff * at(&r, f)?))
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

fn at<T: Copy>(s: &[T], i: usize) -> Result<T> {
    s.get(i).copied().ok_or_else(|| Error::Internal(format!("index {i} is past the end of a {}-entry array", s.len())))
}

fn face_of(mesh: &Mesh, f: usize) -> Result<&Face> {
    mesh.faces().get(f).ok_or_else(|| Error::Internal(format!("face {f} is not in the mesh")))
}

/// `term(f)` for every face, in parallel on fixed blocks, in face order.
fn per_face<T: Send>(mesh: &Mesh, term: impl Fn(usize) -> Result<T> + Sync + Send) -> Result<Vec<T>> {
    map_grained(mesh.faces().len(), FACES_PER_TASK, term).into_iter().collect()
}

/// Σ ±q_f over each cell's faces in face order: +q where the cell owns the face, −q otherwise.
/// A self-periodic face (its neighbour is its owner) is skipped: its two terms cancel.
fn gather<const K: usize>(mesh: &Mesh, q: &[[f64; K]]) -> Result<Vec<[f64; K]>> {
    check_len("face values", q.len(), mesh.faces().len())?;
    map_grained(mesh.cells(), CELLS_PER_TASK, |c| -> Result<[f64; K]> {
        let mut sum = [0.0; K];
        for &f in mesh.faces_of(c) {
            let face = face_of(mesh, f as usize)?;
            if face.is_self_periodic() {
                continue;
            }
            let sign = if face.owner as usize == c { 1.0 } else { -1.0 };
            let v = at(q, f as usize)?;
            for k in 0..K {
                sum[k] += sign * v[k];
            }
        }
        Ok(sum)
    })
    .into_iter()
    .collect()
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
/// g_i + ((du_i − g_i·d)/|d|²) d. Rows are independent; the result is exact for a gradient consistent with du.
fn correct_gradient(mut g: T3, d: V3, du: V3) -> Result<T3> {
    let dd = dot(d, d);
    if !(dd > 0.0 && dd.is_finite()) {
        return Err(Error::Internal("a face's delta has no length".into()));
    }
    for i in 0..3 {
        let c = (du[i] - dot(g[i], d)) / dd;
        g[i] = add(g[i], scale(d, c));
    }
    Ok(g)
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
            let fit = DifferenceFit::new(&m, &fit_include).expect("fit");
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
        let m = random_mesh(ElementKind::Hex8);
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
        let fit = DifferenceFit::new(&m, &[true; 6]).expect("fit");
        assert!(filtered_difference_flux(&m, &fit, &vec![0.0; n - 1], &none_p, 2).is_err());
    }
}
