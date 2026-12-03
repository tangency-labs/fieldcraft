//! Least-squares cell gradients, exact for linear fields.
//!
//! For cell P the gradient minimises Σ w (φ_P + g·d − φ_N)² over the stencil points d: each face
//! neighbour (its centre image) and each included boundary face (its centre), with w = 1/|d|²
//! (Mavriplis 2003). The fit is exact for linear fields wherever the stencil spans three directions
//! (Ferziger, Perić & Street 2020, §9.7).

use crate::mesh::{Mesh, Side};
use crate::vec3::{V3, dot};
use crate::{Error, Result};
use fieldcraft_parallel::map_grained;

type M3 = [[f64; 3]; 3];

/// Cells per parallel task (a fixed partition: results do not depend on the thread count).
const CELLS_PER_TASK: usize = 1024;

/// Cell gradients by weighted least squares: the inverse normal matrix of each cell, with the
/// boundary patches that carry a value.
pub struct LeastSquares {
    inverse: Vec<M3>,
    include: Vec<bool>,
}

impl LeastSquares {
    /// The factorised stencils of `mesh`. `include[p]` says whether boundary faces of patch `p`
    /// carry a value (a point at the face centre).
    pub fn new(mesh: &Mesh, include: &[bool]) -> Result<LeastSquares> {
        check_include(mesh, include)?;
        let inverse = map_grained(mesh.cells(), CELLS_PER_TASK, |c| cell_inverse(mesh, include, c)).into_iter().collect::<Result<Vec<M3>>>()?;
        Ok(LeastSquares { inverse, include: include.to_vec() })
    }

    /// The gradient of each of the N components: `out[c][k]` is ∇φ_k at cell `c`. `boundary(f)`
    /// gives the value at an included boundary face `f`; it is called for no other face.
    pub fn gradient<const N: usize>(&self, mesh: &Mesh, values: &[[f64; N]], boundary: &(dyn Fn(usize) -> [f64; N] + Sync)) -> Result<Vec<[V3; N]>> {
        check_include(mesh, &self.include)?;
        if values.len() != mesh.cells() || self.inverse.len() != mesh.cells() {
            return Err(Error::Invalid(format!(
                "a gradient of {} cells needs {} values and its factorisation of that mesh; got {} values for {} factorised cells",
                mesh.cells(),
                mesh.cells(),
                values.len(),
                self.inverse.len()
            )));
        }
        map_grained(mesh.cells(), CELLS_PER_TASK, |c| cell_gradient(self, mesh, values, boundary, c)).into_iter().collect()
    }
}

/// Per-cell fit of face differences, weighted by the faces' two-point coefficients a_f: g_c = (Σ w d dᵀ)⁻¹ Σ w d r
/// over a cell's faces between cells (w = ½a_f) and the included boundary faces (w = a_f). A self-periodic
/// face contributes its matrix term only (its two sides cancel in r).
pub struct DifferenceFit {
    inverse: Vec<M3>,
    include: Vec<bool>,
}

impl DifferenceFit {
    /// The factorised fits of `mesh`. `include[p]` says whether the faces of patch `p` carry a difference.
    pub fn new(mesh: &Mesh, include: &[bool]) -> Result<DifferenceFit> {
        check_include(mesh, include)?;
        let inverse = map_grained(mesh.cells(), CELLS_PER_TASK, |c| fit_inverse(mesh, include, c)).into_iter().collect::<Result<Vec<M3>>>()?;
        Ok(DifferenceFit { inverse, include: include.to_vec() })
    }

    /// Whether boundary face `f` carries a difference (its patch is included).
    pub fn carries(&self, mesh: &Mesh, f: usize) -> bool {
        match mesh.faces().get(f).map(|x| x.side) {
            Some(Side::Patch(p)) => self.include.get(usize::from(p)).copied().unwrap_or(false),
            _ => false,
        }
    }

    /// The fit of the face differences `r` (one per face, along each face's delta). A face not in the fit is ignored.
    pub fn gradient(&self, mesh: &Mesh, r: &[f64]) -> Result<Vec<V3>> {
        if r.len() != mesh.faces().len() || self.inverse.len() != mesh.cells() {
            return Err(Error::Invalid(format!(
                "a difference fit of {} faces and {} cells needs {} face differences; got {}",
                mesh.faces().len(),
                mesh.cells(),
                mesh.faces().len(),
                r.len()
            )));
        }
        map_grained(mesh.cells(), CELLS_PER_TASK, |c| fit_gradient(self, mesh, r, c)).into_iter().collect()
    }
}

/// Calls `visit(face, w, d, has_difference)` for each face of cell `c` that is in the fit.
fn fit_faces(mesh: &Mesh, include: &[bool], c: usize, mut visit: impl FnMut(usize, f64, V3, bool) -> Result<()>) -> Result<()> {
    for &f in mesh.faces_of(c) {
        let fi = f as usize;
        let face = mesh.faces().get(fi).ok_or_else(|| Error::Internal(format!("face {fi} of cell {c} is out of range")))?;
        match face.side {
            Side::Cell { .. } if face.is_self_periodic() => visit(fi, face.coeff, face.delta, false)?,
            Side::Cell { .. } => visit(fi, 0.5 * face.coeff, face.delta, true)?,
            Side::Patch(p) => match include.get(usize::from(p)) {
                Some(true) => visit(fi, face.coeff, face.delta, true)?,
                Some(false) => {}
                None => return Err(Error::Invalid(format!("boundary patch {p} has no include flag"))),
            },
        }
    }
    Ok(())
}

fn fit_inverse(mesh: &Mesh, include: &[bool], c: usize) -> Result<M3> {
    let mut g = [[0.0f64; 3]; 3];
    fit_faces(mesh, include, c, |_, w, d, _| {
        for (i, row) in g.iter_mut().enumerate() {
            for (j, entry) in row.iter_mut().enumerate() {
                *entry += w * d[i] * d[j];
            }
        }
        Ok(())
    })?;
    Ok(inverse_of(&factor(&g, c)?))
}

fn fit_gradient(fit: &DifferenceFit, mesh: &Mesh, r: &[f64], c: usize) -> Result<V3> {
    let mut b = [0.0f64; 3];
    fit_faces(mesh, &fit.include, c, |f, w, d, has_difference| {
        if has_difference {
            let s = w * *r.get(f).ok_or_else(|| Error::Internal(format!("no difference for face {f}")))?;
            for (bi, &di) in b.iter_mut().zip(d.iter()) {
                *bi += di * s;
            }
        }
        Ok(())
    })?;
    let inv = fit.inverse.get(c).ok_or_else(|| Error::Internal(format!("no fit for cell {c}")))?;
    Ok(mul(inv, b))
}

/// `include` must name every patch of the mesh.
fn check_include(mesh: &Mesh, include: &[bool]) -> Result<()> {
    if include.len() < mesh.patches() {
        return Err(Error::Invalid(format!("the mesh has {} boundary patches but include lists {}", mesh.patches(), include.len())));
    }
    Ok(())
}

/// Where a stencil point's value comes from.
#[derive(Clone, Copy)]
enum Source {
    Cell(usize),
    Boundary(usize),
}

/// Calls `visit(d, source)` for each stencil point of cell `c`, in face order. A self-periodic face
/// gives two points, both with the cell's own value.
fn for_each_point(mesh: &Mesh, include: &[bool], c: usize, mut visit: impl FnMut(V3, Source) -> Result<()>) -> Result<()> {
    for &f in mesh.faces_of(c) {
        let fi = f as usize;
        let face = mesh.faces().get(fi).ok_or_else(|| Error::Internal(format!("face {fi} of cell {c} is out of range")))?;
        let delta = face.delta;
        match face.side {
            Side::Cell { cell, .. } => {
                let nb = cell as usize;
                let owner = face.owner as usize;
                if owner == c && nb == c {
                    visit(delta, Source::Cell(c))?;
                    visit(neg(delta), Source::Cell(c))?;
                } else if owner == c {
                    visit(delta, Source::Cell(nb))?;
                } else if nb == c {
                    visit(neg(delta), Source::Cell(owner))?;
                } else {
                    return Err(Error::Internal(format!("face {fi} does not touch cell {c}")));
                }
            }
            Side::Patch(p) => match include.get(usize::from(p)) {
                Some(true) => visit(delta, Source::Boundary(fi))?,
                Some(false) => {}
                None => return Err(Error::Invalid(format!("boundary patch {p} has no include flag"))),
            },
        }
    }
    Ok(())
}

/// The weight 1/|d|² of a stencil vector; a zero vector (a point on its own cell centre) is refused.
fn weight(d: V3) -> Result<f64> {
    let dd = dot(d, d);
    if !(dd > 0.0 && dd.is_finite()) {
        return Err(Error::Invalid("a stencil point coincides with its cell centre".into()));
    }
    Ok(1.0 / dd)
}

/// The symmetric inverse of the cell's normal matrix Σ w d dᵀ.
fn cell_inverse(mesh: &Mesh, include: &[bool], c: usize) -> Result<M3> {
    let mut g = [[0.0f64; 3]; 3];
    for_each_point(mesh, include, c, |d, _| {
        let w = weight(d)?;
        for (i, row) in g.iter_mut().enumerate() {
            for (j, entry) in row.iter_mut().enumerate() {
                *entry += w * d[i] * d[j];
            }
        }
        Ok(())
    })?;
    Ok(inverse_of(&factor(&g, c)?))
}

/// Lower-triangular L with L Lᵀ = g. A pivot not above `PIVOT_TOLERANCE` times the original diagonal
/// entry means the stencil does not span three directions.
fn factor(g: &M3, c: usize) -> Result<M3> {
    let mut l = [[0.0f64; 3]; 3];
    for j in 0..3 {
        let mut pivot = g[j][j];
        for k in 0..j {
            pivot -= l[j][k] * l[j][k];
        }
        if !(pivot > fieldcraft_solver::cholesky::PIVOT_TOLERANCE * g[j][j]) {
            return Err(Error::Invalid(format!("cell {c}: its neighbours and boundary points do not span three directions, so it has no gradient")));
        }
        l[j][j] = pivot.sqrt();
        for i in j + 1..3 {
            let mut s = g[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            l[i][j] = s / l[j][j];
        }
    }
    Ok(l)
}

/// (L Lᵀ)⁻¹ by solving for each unit vector, symmetrised so the stored inverse is exactly symmetric.
fn inverse_of(l: &M3) -> M3 {
    let mut inv = [[0.0f64; 3]; 3];
    for j in 0..3 {
        let mut y = [0.0f64; 3];
        for i in 0..3 {
            let mut s = if i == j { 1.0 } else { 0.0 };
            for k in 0..i {
                s -= l[i][k] * y[k];
            }
            y[i] = s / l[i][i];
        }
        let mut x = [0.0f64; 3];
        for i in (0..3).rev() {
            let mut s = y[i];
            for k in i + 1..3 {
                s -= l[k][i] * x[k];
            }
            x[i] = s / l[i][i];
        }
        for i in 0..3 {
            inv[i][j] = x[i];
        }
    }
    for i in 0..3 {
        for j in 0..i {
            let m = 0.5 * (inv[i][j] + inv[j][i]);
            inv[i][j] = m;
            inv[j][i] = m;
        }
    }
    inv
}

/// Gradient of each component at cell `c`: g_k = G⁻¹ Σ w d (φ_N,k − φ_P,k).
fn cell_gradient<const N: usize>(
    ls: &LeastSquares,
    mesh: &Mesh,
    values: &[[f64; N]],
    boundary: &(dyn Fn(usize) -> [f64; N] + Sync),
    c: usize,
) -> Result<[V3; N]> {
    let vp = *values.get(c).ok_or_else(|| Error::Internal(format!("no value for cell {c}")))?;
    let mut b = [[0.0f64; 3]; N];
    for_each_point(mesh, &ls.include, c, |d, source| {
        let w = weight(d)?;
        let vn = match source {
            Source::Cell(nb) => *values.get(nb).ok_or_else(|| Error::Internal(format!("no value for cell {nb}")))?,
            Source::Boundary(f) => boundary(f),
        };
        for (bk, (&n, &p)) in b.iter_mut().zip(vn.iter().zip(vp.iter())) {
            let s = w * (n - p);
            for (bi, &di) in bk.iter_mut().zip(d.iter()) {
                *bi += di * s;
            }
        }
        Ok(())
    })?;
    let inv = ls.inverse.get(c).ok_or_else(|| Error::Internal(format!("no factorisation for cell {c}")))?;
    let mut out = [[0.0f64; 3]; N];
    for (ok, bk) in out.iter_mut().zip(b.iter()) {
        *ok = mul(inv, *bk);
    }
    Ok(out)
}

fn neg(a: V3) -> V3 {
    [-a[0], -a[1], -a[2]]
}

fn mul(m: &M3, v: V3) -> V3 {
    [0, 1, 2].map(|i| dot(m[i], v))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::Periodic;
    use crate::testing::{box_mesh, jittered_box};
    use fieldcraft_model::ElementKind;
    use std::f64::consts::PI;

    const ALL: [bool; 6] = [true; 6];

    /// A 6×5×4 unit box whose interior nodes move by up to 0.2 of a cell.
    fn distorted_box(kind: ElementKind) -> Mesh {
        jittered_box(kind, [1.0; 3], [6, 5, 4], 0.2)
    }

    fn linear(x: V3) -> f64 {
        1.0 + 2.0 * x[0] - 3.0 * x[1] + 0.5 * x[2]
    }

    /// Every cell's gradient of the linear field, with the boundary values or with a NaN boundary
    /// (which a fit that ignores the excluded patches never reads).
    fn assert_linear_exact(kind: ElementKind, include: &[bool], use_boundary: bool) {
        let m = distorted_box(kind);
        let ls = LeastSquares::new(&m, include).expect("factorised");
        let values: Vec<[f64; 1]> = m.centres().iter().map(|&x| [linear(x)]).collect();
        let exact = |f: usize| [linear(m.faces()[f].centre)];
        let nan = |_: usize| [f64::NAN];
        let g = if use_boundary { ls.gradient(&m, &values, &exact) } else { ls.gradient(&m, &values, &nan) }.expect("gradient");
        assert_eq!(g.len(), m.cells());
        for (c, gc) in g.iter().enumerate() {
            for (got, want) in gc[0].iter().zip([2.0, -3.0, 0.5]) {
                assert!((got - want).abs() <= 1e-10, "cell {c}: {:?}", gc[0]);
            }
        }
    }

    /// A linear field's gradient is exact on a distorted hex and a distorted wedge mesh, with the
    /// boundary values and with interior neighbours only.
    #[test]
    fn linear_field_is_exact_on_distorted_hex_and_wedge() {
        for kind in [ElementKind::Hex8, ElementKind::Wedge6] {
            assert_linear_exact(kind, &ALL, true);
        }
        // From neighbours alone: every hexahedron has one across each axis; a corner wedge has only
        // the cell above and its diagonal partner, two directions, so wedges need boundary points.
        assert_linear_exact(ElementKind::Hex8, &[false; 6], false);
    }

    fn quadratic(x: V3) -> f64 {
        x[0] * x[0] + x[1] * x[1] + x[2] * x[2]
    }

    /// (max error over all cells, max error over the interior cells) of the gradient of x²+y²+z²
    /// on a uniform n³ box with every patch's exact values.
    fn quadratic_errors(n: usize) -> (f64, f64) {
        let m = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [n, n, n], &[]);
        let ls = LeastSquares::new(&m, &ALL).expect("factorised");
        let values: Vec<[f64; 1]> = m.centres().iter().map(|&x| [quadratic(x)]).collect();
        let g = ls.gradient(&m, &values, &|f| [quadratic(m.faces()[f].centre)]).expect("gradient");
        let (mut all, mut interior) = (0.0f64, 0.0f64);
        for (c, gc) in g.iter().enumerate() {
            let x = m.centres()[c];
            let want = [2.0 * x[0], 2.0 * x[1], 2.0 * x[2]];
            let err = gc[0].iter().zip(want).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            all = all.max(err);
            let inner = m.faces_of(c).iter().all(|&f| matches!(m.faces()[f as usize].side, Side::Cell { .. }));
            if inner {
                interior = interior.max(err);
            }
        }
        (all, interior)
    }

    /// The central symmetric stencil of a uniform grid is exact for quadratics; boundary cells are
    /// one-sided, so the error there falls with the grid.
    #[test]
    fn quadratic_field_converges() {
        let (coarse, interior8) = quadratic_errors(8);
        let (fine, interior16) = quadratic_errors(16);
        assert!(coarse / fine >= 1.8, "coarse {coarse} fine {fine}");
        assert!(interior8 < 1e-12 && interior16 < 1e-12, "interior {interior8} {interior16}");
    }

    /// Max error of ∂φ/∂x for sin(2πx) on an n×n×1 periodic box in x, y and z.
    fn periodic_sine_error(n: usize) -> f64 {
        let periodic = [
            Periodic { a: 5, b: 3, shift: [1.0, 0.0, 0.0] },
            Periodic { a: 2, b: 4, shift: [0.0, 1.0, 0.0] },
            Periodic { a: 0, b: 1, shift: [0.0, 0.0, 0.1] },
        ];
        let m = box_mesh(ElementKind::Hex8, [1.0, 1.0, 0.1], [n, n, 1], &periodic);
        let ls = LeastSquares::new(&m, &ALL).expect("factorised");
        let phi = |x: V3| libm::sin(2.0 * PI * x[0]);
        let values: Vec<[f64; 1]> = m.centres().iter().map(|&x| [phi(x)]).collect();
        let g = ls.gradient(&m, &values, &|f| [phi(m.faces()[f].centre)]).expect("gradient");
        let mut err = 0.0f64;
        for (c, gc) in g.iter().enumerate() {
            let x = m.centres()[c][0];
            err = err.max((gc[0][0] - 2.0 * PI * libm::cos(2.0 * PI * x)).abs());
            assert!(gc[0][2].abs() <= 1e-12, "cell {c}: dz {}", gc[0][2]);
        }
        err
    }

    /// The gradient of a sine across periodic pairs converges at second order.
    #[test]
    fn periodic_sine_is_second_order() {
        let coarse = periodic_sine_error(16);
        let fine = periodic_sine_error(32);
        let ratio = coarse / fine;
        assert!((3.6..=4.4).contains(&ratio), "ratio {ratio} (coarse {coarse}, fine {fine})");
    }

    /// Without its z patches a periodic-x-y slab has no z direction in any stencil: refused.
    #[test]
    fn flat_stencil_is_refused() {
        let periodic = [Periodic { a: 5, b: 3, shift: [1.0, 0.0, 0.0] }, Periodic { a: 2, b: 4, shift: [0.0, 1.0, 0.0] }];
        let m = box_mesh(ElementKind::Hex8, [1.0, 1.0, 0.1], [4, 4, 1], &periodic);
        assert!(LeastSquares::new(&m, &[false, false, true, true, true, true]).is_err());
    }

    /// Value and patch lists of the wrong length are refused, not indexed.
    #[test]
    fn wrong_lengths_are_refused() {
        let m = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [2, 2, 2], &[]);
        assert!(LeastSquares::new(&m, &[true; 5]).is_err());
        let ls = LeastSquares::new(&m, &ALL).expect("factorised");
        let short = vec![[0.0f64]; m.cells() - 1];
        assert!(ls.gradient(&m, &short, &|_| [0.0]).is_err());
    }
}
