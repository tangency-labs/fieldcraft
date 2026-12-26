//! Least-squares cell gradients, exact for linear fields.
//!
//! For cell P the gradient minimises Σ w (φ_P + g·d − φ_N)² over the stencil points d: each face
//! neighbour (its centre image) and each included boundary face (its centre), with w = 1/|d|²
//! (Mavriplis 2003). The fit is exact for linear fields wherever the stencil spans three directions
//! (Ferziger, Perić & Street 2020, §9.7). A cell whose face stencil does not span three directions
//! (a wedge corner at two walls) also takes the cells sharing a node with it (Mavriplis 2003, the full
//! stencil); across a periodic pair the face stencil already reaches the partner, so no node image is added.
//! Cells with a spanning face stencil keep it, bit for bit.
//!
//! On a slip wall the point is the foot of the perpendicular from the cell centre instead of the face centre: a field
//! that is even or odd about the plane has the cell's own value, or zero, there, so its fit is the one the cell would
//! have in the whole model, with the cell's mirror image as a neighbour.

use crate::geometry::{CELLS_PER_TASK, FACES_PER_TASK, Geometry, NO_CELL, fill};
use crate::mesh::{Mesh, Side};
use crate::vec3::{V3, add, dot, scale};
use crate::{Error, Result};
use fieldcraft_parallel::map_grained;

type M3 = [[f64; 3]; 3];

/// Whether boundary patch `patch` carries a value or a difference, by its include flag (callers check first that
/// the flags name every patch of the mesh: `check_include`).
fn included(include: &[bool], patch: u16) -> bool {
    include.get(usize::from(patch)).copied().unwrap_or(false)
}

/// Cell gradients by weighted least squares: the inverse normal matrix of each cell, with the
/// boundary patches that carry a value.
pub struct LeastSquares {
    inverse: Vec<M3>,
    include: Vec<bool>,
    /// The patches whose points are the feet of the perpendiculars from the cell centres.
    mirrors: Vec<bool>,
    /// Cell `c`'s vertex points are `extra_cell[extra_ptr[c]..extra_ptr[c + 1]]` with vectors `extra_d`.
    extra_ptr: Vec<u32>,
    extra_cell: Vec<u32>,
    extra_d: Vec<V3>,
    /// 1/|d|² of each vertex point.
    extra_w: Vec<f64>,
    /// The face path steps of each face, `path_steps[face_ptr[f]..face_ptr[f + 1]]`, in ascending (point, cell) order.
    face_ptr: Vec<u32>,
    path_steps: Vec<PathStep>,
}

/// One step of a vertex point's face path, carried by a face: the point (an index into `extra_d`), the cell whose
/// vertex point it is, and +1 when the step leaves the face's owner, −1 when it enters.
#[derive(Clone, Copy)]
struct PathStep {
    point: u32,
    cell: u32,
    sign: f64,
}

impl LeastSquares {
    /// Each cell's symmetric inverse normal matrix, and the patches whose faces carry a value.
    pub fn inverse(&self) -> &[M3] {
        &self.inverse
    }
    pub fn include(&self) -> &[bool] {
        &self.include
    }

    /// The factorised stencils of `mesh`. `include[p]` says whether boundary faces of patch `p`
    /// carry a value (a point at the face centre).
    pub fn new(mesh: &Mesh, include: &[bool]) -> Result<LeastSquares> {
        LeastSquares::mirrored(mesh, include, &vec![false; mesh.patches()])
    }

    /// [`LeastSquares::new`] where an included face of a patch in `mirrors` carries its value at the foot of the
    /// perpendicular from its cell's centre to the face's plane (a slip wall).
    pub fn mirrored(mesh: &Mesh, include: &[bool], mirrors: &[bool]) -> Result<LeastSquares> {
        check_include(mesh, include)?;
        check_include(mesh, mirrors)?;
        let stencils = stencils(mesh, include, mirrors)?;
        let mut inverse = Vec::with_capacity(stencils.len());
        let mut extra_ptr = vec![0u32];
        let (mut extra_cell, mut extra_d, mut extra_w) = (Vec::new(), Vec::new(), Vec::new());
        let mut by_face: Vec<Vec<PathStep>> = vec![Vec::new(); mesh.faces().len()];
        for (c, (inv, extra)) in stencils.into_iter().enumerate() {
            inverse.push(inv);
            for point in extra {
                let index = u32::try_from(extra_d.len()).map_err(|_| Error::Limit("the vertex stencils hold more than 2^32 points".into()))?;
                for &(face, sign) in &point.path {
                    let steps = by_face.get_mut(face as usize).ok_or_else(|| Error::Internal(format!("path face {face} is not in the mesh")))?;
                    steps.push(PathStep { point: index, cell: c as u32, sign });
                }
                extra_cell.push(point.cell);
                extra_w.push(weight(point.d)?);
                extra_d.push(point.d);
            }
            extra_ptr.push(u32::try_from(extra_cell.len()).map_err(|_| Error::Limit("the vertex stencils hold more than 2^32 points".into()))?);
        }
        let mut face_ptr = Vec::with_capacity(by_face.len() + 1);
        let mut path_steps = Vec::new();
        face_ptr.push(0u32);
        for steps in by_face {
            path_steps.extend(steps);
            face_ptr.push(u32::try_from(path_steps.len()).map_err(|_| Error::Limit("the vertex paths hold more than 2^32 steps".into()))?);
        }
        Ok(LeastSquares {
            inverse,
            include: include.to_vec(),
            mirrors: mirrors.to_vec(),
            extra_ptr,
            extra_cell,
            extra_d,
            extra_w,
            face_ptr,
            path_steps,
        })
    }

    /// The stencil point of included boundary face `f` as seen from its cell, and its weight 1/|d|².
    fn boundary_point(&self, g: &Geometry, f: usize) -> (V3, f64) {
        if included(&self.mirrors, g.patch[f]) {
            let d = normal_part(g.delta[f], g.area[f]);
            (d, 1.0 / dot(d, d))
        } else {
            (g.delta[f], g.inv_dd[f])
        }
    }

    /// The path steps of face `f` in the order `transpose_into` sums them: the cell whose vertex point's path crosses it,
    /// that point's vector from the cell's centre, and the step's sign (+1 leaving the face's owner).
    /// `Error::Internal` when `f` or a stored point is out of range.
    pub fn face_path_steps(&self, f: usize) -> Result<Vec<(u32, V3, f64)>> {
        let (Some(&a), Some(&b)) = (self.face_ptr.get(f), self.face_ptr.get(f + 1)) else {
            return Err(Error::Internal(format!("face {f} has no path offsets")));
        };
        let steps = self.path_steps.get(a as usize..b as usize).ok_or_else(|| Error::Internal(format!("face {f}'s path steps are out of range")))?;
        steps
            .iter()
            .map(|s| {
                let d = self.extra_d.get(s.point as usize).ok_or_else(|| Error::Internal(format!("path point {} is out of range", s.point)))?;
                Ok((s.cell, *d, s.sign))
            })
            .collect()
    }

    /// The vertex points of cell `c` beyond its face stencil: neighbour cells (ascending) and their vectors from the
    /// cell centre. Empty for a cell whose face stencil spans three directions.
    pub fn extra(&self, cell: usize) -> (&[u32], &[V3]) {
        match (self.extra_ptr.get(cell), self.extra_ptr.get(cell + 1)) {
            (Some(&a), Some(&b)) => {
                (self.extra_cell.get(a as usize..b as usize).unwrap_or(&[]), self.extra_d.get(a as usize..b as usize).unwrap_or(&[]))
            }
            _ => (&[], &[]),
        }
    }

    /// The gradient of each of the N components: `out[c][k]` is ∇φ_k at cell `c`. `boundary(f)`
    /// gives the value at an included boundary face `f`; it is called for no other face.
    pub fn gradient<const N: usize>(&self, mesh: &Mesh, values: &[[f64; N]], boundary: &(dyn Fn(usize) -> [f64; N] + Sync)) -> Result<Vec<[V3; N]>> {
        let mut out = vec![[[0.0; 3]; N]; mesh.cells()];
        self.gradient_into(mesh, values, boundary, &mut out)?;
        Ok(out)
    }

    /// [`LeastSquares::gradient`] into `out`, one entry per cell.
    pub fn gradient_into<const N: usize>(
        &self,
        mesh: &Mesh,
        values: &[[f64; N]],
        boundary: &(dyn Fn(usize) -> [f64; N] + Sync),
        out: &mut [[V3; N]],
    ) -> Result<()> {
        check_include(mesh, &self.include)?;
        if values.len() != mesh.cells() || self.inverse.len() != mesh.cells() || self.extra_ptr.len() != mesh.cells() + 1 || out.len() != mesh.cells()
        {
            return Err(Error::Invalid(format!(
                "a gradient of {} cells needs {} values, its factorisation of that mesh and {} outputs; got {} values for {} factorised cells and {} outputs",
                mesh.cells(),
                mesh.cells(),
                mesh.cells(),
                values.len(),
                self.inverse.len(),
                out.len()
            )));
        }
        let g = mesh.geometry();
        fill(out, CELLS_PER_TASK, |c| cell_gradient(self, g, values, boundary, c));
        Ok(())
    }

    /// The gradient of cell `c` alone: `gradient_into`'s entry for it, bit for bit. `values` holds every cell's value
    /// (only `c` and its stencil are read) and `boundary(f)` an included boundary face's. `Error::Invalid` when `c`
    /// or `values` do not fit the mesh.
    pub fn gradient_at<const N: usize>(
        &self,
        mesh: &Mesh,
        values: &[[f64; N]],
        boundary: &(dyn Fn(usize) -> [f64; N] + Sync),
        c: usize,
    ) -> Result<[V3; N]> {
        if c >= mesh.cells() || values.len() != mesh.cells() || self.inverse.len() != mesh.cells() || self.extra_ptr.len() != mesh.cells() + 1 {
            return Err(Error::Invalid(format!("cell {c} of {} needs {} values and its factorisation of that mesh", mesh.cells(), mesh.cells())));
        }
        Ok(cell_gradient(self, mesh.geometry(), values, boundary, c))
    }

    /// The transpose of [`LeastSquares::gradient_into`] on the face stencil: for per-cell moments W_c, one weight per
    /// face, t_f, with Σ_c g_c·W_c = Σ_f t_f (φ_N − φ_P) + Σ_b t_b (φ_b − φ_P) for every φ and boundary value φ_b.
    /// With β_c = G_c⁻¹ W_c: t_f = d·(β_P + β_N)/|d|² between cells, t_b = d·β_P/|d|² on an included boundary face, 0
    /// otherwise. A vertex point's weight is carried by the faces of its path. `beta` is the caller's per-cell buffer
    /// for β_c.
    pub fn transpose_into(&self, mesh: &Mesh, moments: &[V3], beta: &mut [V3], out: &mut [f64]) -> Result<()> {
        check_include(mesh, &self.include)?;
        if moments.len() != mesh.cells()
            || beta.len() != mesh.cells()
            || self.inverse.len() != mesh.cells()
            || out.len() != mesh.faces().len()
            || self.face_ptr.len() != mesh.faces().len() + 1
        {
            return Err(Error::Invalid(format!(
                "a transposed gradient of {} cells and {} faces needs {} moments, {} cell buffer entries, {} face weights and {} path offsets; got {} moments, {} buffer entries, {} weights and {} path offsets",
                mesh.cells(),
                mesh.faces().len(),
                mesh.cells(),
                mesh.cells(),
                mesh.faces().len(),
                mesh.faces().len() + 1,
                moments.len(),
                beta.len(),
                out.len(),
                self.face_ptr.len()
            )));
        }
        fill(beta, CELLS_PER_TASK, |c| mul(&self.inverse[c], moments[c]));
        let g = mesh.geometry();
        fill(out, FACES_PER_TASK, |f| {
            let d = g.delta[f];
            let w = g.inv_dd[f];
            let o = g.owner[f] as usize;
            let face = match g.neighbour[f] {
                NO_CELL if included(&self.include, g.patch[f]) => {
                    let (d, w) = self.boundary_point(g, f);
                    w * dot(d, beta[o])
                }
                NO_CELL => 0.0,
                n if n as usize == o => 0.0,
                n => w * dot(d, add(beta[o], beta[n as usize])),
            };
            face + self.path_weight(f, beta)
        });
        Ok(())
    }

    /// The weight that the vertex points whose paths cross face `f` add to it: for each step, sign · d_v·β_c/|d_v|².
    fn path_weight(&self, f: usize, beta: &[V3]) -> f64 {
        let (a, b) = (self.face_ptr[f] as usize, self.face_ptr[f + 1] as usize);
        self.path_steps[a..b]
            .iter()
            .map(|step| {
                let p = step.point as usize;
                step.sign * self.extra_w[p] * dot(self.extra_d[p], beta[step.cell as usize])
            })
            .sum()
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
    /// Each cell's symmetric inverse normal matrix, and the patches whose faces carry a value.
    pub fn inverse(&self) -> &[M3] {
        &self.inverse
    }
    pub fn include(&self) -> &[bool] {
        &self.include
    }

    /// The factorised fits of `mesh`. `include[p]` says whether the faces of patch `p` carry a difference; `walls[p]`
    /// whether patch `p` is a wall, whose faces a cell short of three directions also fits with a zero normal difference.
    pub fn new(mesh: &Mesh, include: &[bool], walls: &[bool]) -> Result<DifferenceFit> {
        DifferenceFit::mirrored(mesh, include, walls, &vec![false; mesh.patches()])
    }

    /// [`DifferenceFit::new`] where a face of a patch in `mirrors` (a slip wall) always counts as the face to the cell's
    /// mirror image, whose value is the cell's own: half the coefficient a/2 along the vector 2 dₙ to the image, dₙ the
    /// perpendicular to the plane, which is w d dᵀ = a dₙ dₙᵀ with a zero difference.
    pub fn mirrored(mesh: &Mesh, include: &[bool], walls: &[bool], mirrors: &[bool]) -> Result<DifferenceFit> {
        check_include(mesh, include)?;
        check_include(mesh, walls)?;
        check_include(mesh, mirrors)?;
        let inverse = map_grained(mesh.cells(), CELLS_PER_TASK, |c| fit_inverse(mesh, include, (walls, mirrors), c))
            .into_iter()
            .collect::<Result<Vec<M3>>>()?;
        Ok(DifferenceFit { inverse, include: include.to_vec() })
    }

    /// Whether a boundary face on patch `patch` carries a difference (its patch is included).
    pub(crate) fn includes_patch(&self, patch: u16) -> bool {
        included(&self.include, patch)
    }

    /// The fit of the face differences `r` (one per face, along each face's delta). A face not in the fit is ignored.
    pub fn gradient(&self, mesh: &Mesh, r: &[f64]) -> Result<Vec<V3>> {
        let mut out = vec![[0.0; 3]; mesh.cells()];
        self.gradient_into(mesh, r, &mut out)?;
        Ok(out)
    }

    /// [`DifferenceFit::gradient`] into `out`, one entry per cell.
    pub fn gradient_into(&self, mesh: &Mesh, r: &[f64], out: &mut [V3]) -> Result<()> {
        check_include(mesh, &self.include)?;
        if r.len() != mesh.faces().len() || self.inverse.len() != mesh.cells() || out.len() != mesh.cells() {
            return Err(Error::Invalid(format!(
                "a difference fit of {} faces and {} cells needs {} face differences and {} outputs; got {} differences and {} outputs",
                mesh.faces().len(),
                mesh.cells(),
                mesh.faces().len(),
                mesh.cells(),
                r.len(),
                out.len()
            )));
        }
        let g = mesh.geometry();
        fill(out, CELLS_PER_TASK, |c| fit_gradient(self, g, r, c));
        Ok(())
    }
}

/// Calls `visit(w, d)` for each face of cell `c` that is in the fit.
/// With `walls_too`, a face of an excluded wall patch also counts: a zero normal difference (r = 0, so it adds to
/// the matrix only). A face of a mirror patch counts so always, along the perpendicular to it.
fn fit_faces(
    mesh: &Mesh,
    include: &[bool],
    (walls, mirrors): (&[bool], &[bool]),
    c: usize,
    walls_too: bool,
    mut visit: impl FnMut(f64, V3),
) -> Result<()> {
    for &f in mesh.faces_of(c) {
        let fi = f as usize;
        let face = mesh.faces().get(fi).ok_or_else(|| Error::Internal(format!("face {fi} of cell {c} is out of range")))?;
        match face.side {
            Side::Cell { .. } if face.is_self_periodic() => visit(face.coeff, face.delta),
            Side::Cell { .. } => visit(0.5 * face.coeff, face.delta),
            Side::Patch(p) => match include.get(usize::from(p)) {
                Some(true) => visit(face.coeff, face.delta),
                Some(false) if included(mirrors, p) => visit(face.coeff, normal_part(face.delta, face.area)),
                Some(false) if walls_too && included(walls, p) => visit(face.coeff, face.delta),
                Some(false) => {}
                None => return Err(Error::Invalid(format!("boundary patch {p} has no include flag"))),
            },
        }
    }
    Ok(())
}

/// A cell whose carried faces do not span three directions also fits its wall faces with a zero normal difference;
/// every other cell keeps its fit.
fn fit_inverse(mesh: &Mesh, include: &[bool], walls: (&[bool], &[bool]), c: usize) -> Result<M3> {
    let normal_matrix = |walls_too: bool| -> Result<M3> {
        let mut g = [[0.0f64; 3]; 3];
        fit_faces(mesh, include, walls, c, walls_too, |w, d| add_outer(&mut g, w, d))?;
        Ok(g)
    };
    let g = normal_matrix(false)?;
    let (l, spanning) = decompose(&g);
    if spanning {
        return Ok(inverse_of(&l));
    }
    Ok(inverse_of(&factor(&normal_matrix(true)?, c)?))
}

/// The fit of cell `c` from the flat geometry, in face order. A self-periodic face has no difference;
/// a face between cells counts with half its coefficient, a carried boundary face with all of it.
fn fit_gradient(fit: &DifferenceFit, g: &Geometry, r: &[f64], c: usize) -> V3 {
    let mut b = [0.0f64; 3];
    let (faces, signs) = g.faces_of(c);
    for (&f, &sign) in faces.iter().zip(signs) {
        let f = f as usize;
        let w = if sign == 0.0 {
            continue;
        } else if g.neighbour[f] == NO_CELL {
            if !fit.includes_patch(g.patch[f]) {
                continue;
            }
            g.coeff[f]
        } else {
            0.5 * g.coeff[f]
        };
        let s = w * r[f];
        for (bi, &di) in b.iter_mut().zip(g.delta[f].iter()) {
            *bi += di * s;
        }
    }
    mul(&fit.inverse[c], b)
}

/// `include` (or any per-patch flags) must name every patch of the mesh.
fn check_include(mesh: &Mesh, include: &[bool]) -> Result<()> {
    if include.len() < mesh.patches() {
        return Err(Error::Invalid(format!("the mesh has {} boundary patches but include lists {}", mesh.patches(), include.len())));
    }
    Ok(())
}

/// Calls `visit(d)` for each stencil vector of cell `c`, in face order: the face delta seen from the cell,
/// negated on the neighbour side. A self-periodic face gives two vectors, d and −d.
fn for_each_point(mesh: &Mesh, include: &[bool], mirrors: &[bool], c: usize, mut visit: impl FnMut(V3) -> Result<()>) -> Result<()> {
    for &f in mesh.faces_of(c) {
        let fi = f as usize;
        let face = mesh.faces().get(fi).ok_or_else(|| Error::Internal(format!("face {fi} of cell {c} is out of range")))?;
        let delta = face.delta;
        match face.side {
            Side::Cell { cell, .. } => {
                let nb = cell as usize;
                let owner = face.owner as usize;
                if owner == c && nb == c {
                    visit(delta)?;
                    visit(neg(delta))?;
                } else if owner == c {
                    visit(delta)?;
                } else if nb == c {
                    visit(neg(delta))?;
                } else {
                    return Err(Error::Internal(format!("face {fi} does not touch cell {c}")));
                }
            }
            Side::Patch(p) => match include.get(usize::from(p)) {
                Some(true) if included(mirrors, p) => visit(normal_part(delta, face.area))?,
                Some(true) => visit(delta)?,
                Some(false) => {}
                None => return Err(Error::Invalid(format!("boundary patch {p} has no include flag"))),
            },
        }
    }
    Ok(())
}

/// The part of `d` along the normal of the area vector `s`.
pub(crate) fn normal_part(d: V3, s: V3) -> V3 {
    scale(s, dot(d, s) / dot(s, s))
}

/// The weight 1/|d|² of a stencil vector; a zero vector (a point on its own cell centre) is refused.
fn weight(d: V3) -> Result<f64> {
    let dd = dot(d, d);
    if !(dd > 0.0 && dd.is_finite()) {
        return Err(Error::Invalid("a stencil point coincides with its cell centre".into()));
    }
    Ok(1.0 / dd)
}

/// `g += w d dᵀ`.
fn add_outer(g: &mut M3, w: f64, d: V3) {
    for (i, row) in g.iter_mut().enumerate() {
        for (j, entry) in row.iter_mut().enumerate() {
            *entry += w * d[i] * d[j];
        }
    }
}

/// The cells of each node, ascending: `cells[ptr[n]..ptr[n + 1]]` (one counting pass, one fill).
struct NodeCells {
    ptr: Vec<u32>,
    cells: Vec<u32>,
}

impl NodeCells {
    fn new(mesh: &Mesh) -> Result<NodeCells> {
        let nodes = mesh.boundary_node_cells().flat_map(|(_, ns)| ns.iter().copied()).max().map_or(0, |n| n as usize + 1);
        let mut ptr = vec![0u32; nodes + 1];
        for (_, ns) in mesh.boundary_node_cells() {
            for &n in ns {
                if let Some(count) = ptr.get_mut(n as usize + 1) {
                    *count += 1;
                }
            }
        }
        for n in 0..nodes {
            ptr[n + 1] += ptr[n];
        }
        let mut next = ptr.clone();
        let mut cells = vec![0u32; ptr[nodes] as usize];
        for (c, ns) in mesh.boundary_node_cells() {
            for &n in ns {
                if let Some(at) = next.get_mut(n as usize) {
                    cells[*at as usize] = u32::try_from(c).map_err(|_| Error::Limit("a finite-volume mesh has more than 2^32 cells".into()))?;
                    *at += 1;
                }
            }
        }
        Ok(NodeCells { ptr, cells })
    }

    fn of(&self, node: u32) -> &[u32] {
        match (self.ptr.get(node as usize), self.ptr.get(node as usize + 1)) {
            (Some(&a), Some(&b)) => self.cells.get(a as usize..b as usize).unwrap_or(&[]),
            _ => &[],
        }
    }
}

/// A vertex point of a walled corner cell: the neighbour cell, its vector from the cell centre, and the face path from
/// the cell to it as (face, sign) steps, sign +1 when the step leaves the face's owner.
struct VertexPoint {
    cell: u32,
    d: V3,
    path: Vec<(u32, f64)>,
}

/// One cell's stencil: its inverse normal matrix and the vertex points beyond the face stencil.
type Stencil = (M3, Vec<VertexPoint>);

/// Every cell's stencil. The vertex neighbours are looked up (and the node-to-cell map built) only for the cells
/// whose face stencil does not span three directions.
fn stencils(mesh: &Mesh, include: &[bool], mirrors: &[bool]) -> Result<Vec<Stencil>> {
    // The factor and inverse run per cell on fixed blocks; a deficient cell keeps its face matrix for the widening.
    let faces = map_grained(mesh.cells(), CELLS_PER_TASK, |c| {
        let g = face_normal_matrix(mesh, include, mirrors, c)?;
        let (l, spanning) = decompose(&g);
        Ok(if spanning { (inverse_of(&l), None) } else { ([[0.0; 3]; 3], Some(g)) })
    })
    .into_iter()
    .collect::<Result<Vec<(M3, Option<M3>)>>>()?;
    let mut out: Vec<Stencil> = Vec::with_capacity(faces.len());
    let mut deficient = Vec::new();
    for (c, &(inv, g)) in faces.iter().enumerate() {
        if g.is_some() {
            deficient.push(c);
        }
        out.push((inv, Vec::new()));
    }
    if deficient.is_empty() {
        return Ok(out);
    }
    let node_cells = NodeCells::new(mesh)?;
    for &c in &deficient {
        let g = faces.get(c).and_then(|&(_, g)| g).ok_or_else(|| Error::Internal(format!("cell {c} has no face matrix")))?;
        if let Some(slot) = out.get_mut(c) {
            *slot = vertex_stencil(mesh, &node_cells, c, g)?;
        }
    }
    Ok(out)
}

/// The normal matrix Σ w d dᵀ of cell `c` over its face points.
fn face_normal_matrix(mesh: &Mesh, include: &[bool], mirrors: &[bool], c: usize) -> Result<M3> {
    let mut g = [[0.0f64; 3]; 3];
    for_each_point(mesh, include, mirrors, c, |d| {
        add_outer(&mut g, weight(d)?, d);
        Ok(())
    })?;
    Ok(g)
}

/// The inverse of the face matrix `g` of a cell that does not span three directions, widened by the vertex
/// neighbours (returned with their vectors).
fn vertex_stencil(mesh: &Mesh, node_cells: &NodeCells, c: usize, mut g: M3) -> Result<Stencil> {
    let face_cells: Vec<u32> = mesh.faces_of(c).iter().filter_map(|&f| mesh.faces().get(f as usize)?.other(c)).map(|n| n as u32).collect();
    let mut extra: Vec<(u32, V3)> = Vec::new();
    for &n in mesh.nodes_of(c) {
        for &other in node_cells.of(n) {
            if other as usize != c && !face_cells.contains(&other) && !extra.iter().any(|&(e, _)| e == other) {
                let (xo, xc) = (mesh.centres().get(other as usize), mesh.centres().get(c));
                let (Some(xo), Some(xc)) = (xo, xc) else { return Err(Error::Internal(format!("cell {other} has no centre"))) };
                extra.push((other, [xo[0] - xc[0], xo[1] - xc[1], xo[2] - xc[2]]));
            }
        }
    }
    extra.sort_by_key(|&(e, _)| e);
    for &(_, d) in &extra {
        add_outer(&mut g, weight(d)?, d);
    }
    let set = share_a_node(mesh, node_cells, c)?;
    let mut points = Vec::with_capacity(extra.len());
    for (cell, d) in extra {
        let path = face_path(mesh, &set, c, cell as usize)?;
        points.push(VertexPoint { cell, d, path });
    }
    Ok((inverse_of(&factor(&g, c)?), points))
}

/// The cells that share a node with `c` (ascending, `c` included).
fn share_a_node(mesh: &Mesh, node_cells: &NodeCells, c: usize) -> Result<Vec<u32>> {
    let mut set: Vec<u32> = mesh.nodes_of(c).iter().flat_map(|&n| node_cells.of(n).iter().copied()).collect();
    set.sort_unstable();
    set.dedup();
    if set.binary_search(&(c as u32)).is_err() {
        return Err(Error::Internal(format!("cell {c} is not among the cells of its own nodes")));
    }
    Ok(set)
}

/// The face path from cell `from` to cell `to` through cells of `set` (breadth-first, each cell once): the faces it
/// crosses, each with the sign of the step. Refused when no such path exists.
fn face_path(mesh: &Mesh, set: &[u32], from: usize, to: usize) -> Result<Vec<(u32, f64)>> {
    // The step that reached each cell of `set`: (previous cell, face, sign), by position in `set`.
    let mut reached: Vec<Option<(usize, u32, f64)>> = vec![None; set.len()];
    let Ok(start) = set.binary_search(&(from as u32)) else { return Err(Error::Internal(format!("cell {from} is not in its node set"))) };
    let Ok(goal) = set.binary_search(&(to as u32)) else {
        return Err(Error::Invalid(format!("cell {from}: its vertex neighbour {to} is not joined to it through faces around their shared node")));
    };
    let mut queue = std::collections::VecDeque::from([start]);
    let mut seen = vec![false; set.len()];
    seen[start] = true;
    while let Some(at) = queue.pop_front() {
        if at == goal {
            break;
        }
        let cell = set[at] as usize;
        for &f in mesh.faces_of(cell) {
            let face = mesh.faces().get(f as usize).ok_or_else(|| Error::Internal(format!("face {f} is not in the mesh")))?;
            let Some(other) = face.other(cell) else { continue };
            if face.is_self_periodic() {
                continue;
            }
            let Ok(next) = set.binary_search(&(other as u32)) else { continue };
            if seen[next] {
                continue;
            }
            seen[next] = true;
            let sign = if face.owner as usize == cell { 1.0 } else { -1.0 };
            reached[next] = Some((at, f, sign));
            queue.push_back(next);
        }
    }
    if !seen[goal] {
        return Err(Error::Invalid(format!("cell {from}: its vertex neighbour {to} is not joined to it through faces around their shared node")));
    }
    let mut path = Vec::new();
    let mut at = goal;
    while at != start {
        let Some((prev, f, sign)) = reached[at] else { return Err(Error::Internal("a reached cell has no step".into())) };
        path.push((f, sign));
        at = prev;
    }
    Ok(path)
}

/// Lower-triangular L with L Lᵀ = g, and whether `g` spans three directions: every pivot above
/// `PIVOT_TOLERANCE` times its original diagonal entry. L is meaningless when it does not.
fn decompose(g: &M3) -> (M3, bool) {
    let mut l = [[0.0f64; 3]; 3];
    for j in 0..3 {
        let mut pivot = g[j][j];
        for k in 0..j {
            pivot -= l[j][k] * l[j][k];
        }
        if !(pivot > fieldcraft_solver::cholesky::PIVOT_TOLERANCE * g[j][j]) {
            return (l, false);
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
    (l, true)
}

/// The factor of `g`; `Error::Invalid` when `g` does not span three directions.
fn factor(g: &M3, c: usize) -> Result<M3> {
    match decompose(g) {
        (l, true) => Ok(l),
        _ => Err(Error::Invalid(format!("cell {c}: its neighbours and boundary points do not span three directions, so it has no gradient"))),
    }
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

/// Adds the stencil point `d` with weight `w` and value `vn` (against the cell's `vp`) to the right-hand side.
fn accumulate<const N: usize>(b: &mut [[f64; 3]; N], w: f64, d: V3, vn: [f64; N], vp: [f64; N]) {
    for (bk, (&n, &p)) in b.iter_mut().zip(vn.iter().zip(vp.iter())) {
        let s = w * (n - p);
        for (bi, &di) in bk.iter_mut().zip(d.iter()) {
            *bi += di * s;
        }
    }
}

/// Gradient of each component at cell `c` from the flat geometry: g_k = G⁻¹ Σ w d (φ_N,k − φ_P,k), the stencil
/// points in face order. A self-periodic face gives its two points (d and −d), both with the cell's own value.
fn cell_gradient<const N: usize>(
    ls: &LeastSquares,
    g: &Geometry,
    values: &[[f64; N]],
    boundary: &(dyn Fn(usize) -> [f64; N] + Sync),
    c: usize,
) -> [V3; N] {
    let vp = values[c];
    let mut b = [[0.0f64; 3]; N];
    let (faces, signs) = g.faces_of(c);
    for (&f, &sign) in faces.iter().zip(signs) {
        let f = f as usize;
        let d = g.delta[f];
        let w = g.inv_dd[f];
        if sign == 0.0 {
            accumulate(&mut b, w, d, vp, vp);
            accumulate(&mut b, w, neg(d), vp, vp);
        } else if sign < 0.0 {
            accumulate(&mut b, w, neg(d), values[g.owner[f] as usize], vp);
        } else {
            match g.neighbour[f] {
                NO_CELL => {
                    if included(&ls.include, g.patch[f]) {
                        let (d, w) = ls.boundary_point(g, f);
                        accumulate(&mut b, w, d, boundary(f), vp);
                    }
                }
                n => accumulate(&mut b, w, d, values[n as usize], vp),
            }
        }
    }
    let (extra_cells, extra_d) = ls.extra(c);
    for (&n, &d) in extra_cells.iter().zip(extra_d) {
        accumulate(&mut b, 1.0 / dot(d, d), d, values[n as usize], vp);
    }
    let mut out = [[0.0f64; 3]; N];
    for (ok, bk) in out.iter_mut().zip(b.iter()) {
        *ok = mul(&ls.inverse[c], *bk);
    }
    out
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

    /// The transposed weights pair with the gradient: Σ_c g_c·W_c equals Σ_f t_f (φ_N − φ_P) + Σ_b t_b (φ_b − φ_P) on a
    /// distorted hex mesh with random values and moments.
    #[test]
    fn transpose_is_the_adjoint_of_the_gradient() {
        assert_transpose_is_adjoint(&distorted_box(ElementKind::Hex8), &ALL);
    }

    /// The same identity on the walled wedge box, its walls left out of the fit: the corner cells' vertex points carry
    /// their weight along the faces of a path, so the identity holds at the corners too (the rounding of the sums).
    #[test]
    fn transpose_is_the_adjoint_at_walled_corner_cells() {
        assert_transpose_is_adjoint(&walled_wedge(), &[false; 6]);
    }

    /// Σ_c g_c·W_c against Σ_f t_f Δφ for random φ, φ_b and moments W, with the gradient and its transpose on `m`.
    fn assert_transpose_is_adjoint(m: &Mesh, include: &[bool]) {
        let ls = LeastSquares::new(m, include).expect("factorised");
        let mut s: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
        };
        let values: Vec<[f64; 1]> = (0..m.cells()).map(|_| [next()]).collect();
        let boundary: Vec<f64> = (0..m.faces().len()).map(|_| next()).collect();
        let moments: Vec<V3> = (0..m.cells()).map(|_| [next(), next(), next()]).collect();
        let g = ls.gradient(m, &values, &|f| [boundary[f]]).expect("gradient");
        let mut beta = vec![[0.0; 3]; m.cells()];
        let mut t = vec![0.0; m.faces().len()];
        ls.transpose_into(m, &moments, &mut beta, &mut t).expect("transpose");
        let lhs: f64 = g.iter().zip(&moments).map(|(gc, w)| dot(gc[0], *w)).sum();
        let lhs_abs: f64 = g.iter().zip(&moments).map(|(gc, w)| dot(gc[0], *w).abs()).sum();
        let terms: Vec<f64> = m
            .faces()
            .iter()
            .enumerate()
            .map(|(f, face)| {
                let o = face.owner as usize;
                match face.neighbour() {
                    Some(nb) => t[f] * (values[nb][0] - values[o][0]),
                    None => t[f] * (boundary[f] - values[o][0]),
                }
            })
            .collect();
        let rhs: f64 = terms.iter().sum();
        // The magnitude of every product that the two sums and the gradient's rounding are built from:
        // w·|d·β_c|·|Δφ| for each stencil point (faces between cells and included boundary faces, then vertex points).
        let beta: Vec<V3> = (0..m.cells()).map(|c| mul(&ls.inverse()[c], moments[c])).collect();
        let mut products = 0.0;
        for (f, face) in m.faces().iter().enumerate() {
            let o = face.owner as usize;
            let w = 1.0 / dot(face.delta, face.delta);
            match face.neighbour() {
                Some(nb) if nb != o => {
                    let dphi = (values[nb][0] - values[o][0]).abs();
                    products += w * (dot(face.delta, beta[o]).abs() + dot(face.delta, beta[nb]).abs()) * dphi;
                }
                None => {
                    if let Side::Patch(p) = face.side
                        && included(include, p)
                    {
                        products += w * dot(face.delta, beta[o]).abs() * (boundary[f] - values[o][0]).abs();
                    }
                }
                _ => {}
            }
        }
        let mut vertex_points = 0;
        for c in 0..m.cells() {
            let (cells, ds) = ls.extra(c);
            for (&n, &d) in cells.iter().zip(ds) {
                products += dot(d, beta[c]).abs() / dot(d, d) * (values[n as usize][0] - values[c][0]).abs();
                vertex_points += 1;
            }
        }
        // Each of the sums adds at most (its number of terms)·ε times the sum of its magnitudes; the gradient's own
        // rounding (G⁻¹ b) is covered by the same products.
        let terms_count = 2 * m.faces().len() + m.cells() + vertex_points;
        let rounding = terms_count as f64 * f64::EPSILON * (lhs_abs + products);
        assert!((lhs - rhs).abs() <= rounding, "Σ g·W {lhs} vs Σ t·Δφ {rhs}, rounding {rounding:e}");
    }

    /// Every vertex point of the walled wedge box has a face path whose signed face differences of a random φ sum to
    /// φ_v − φ_c, to the rounding of its own terms.
    #[test]
    fn every_vertex_point_has_a_face_path() {
        let m = walled_wedge();
        let ls = LeastSquares::new(&m, &[false; 6]).expect("factorised");
        let mut s: u64 = 0x2545_f491_4f6c_dd1d;
        let phi: Vec<f64> = (0..m.cells())
            .map(|_| {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (s >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
            })
            .collect();
        let mut walked = vec![0.0; ls.extra_cell.len()];
        let mut magnitude = vec![0.0; ls.extra_cell.len()];
        let mut length = vec![0usize; ls.extra_cell.len()];
        for f in 0..m.faces().len() {
            let face = &m.faces()[f];
            let Some(nb) = face.neighbour() else { continue };
            let step_difference = phi[nb] - phi[face.owner as usize];
            for step in &ls.path_steps[ls.face_ptr[f] as usize..ls.face_ptr[f + 1] as usize] {
                walked[step.point as usize] += step.sign * step_difference;
                magnitude[step.point as usize] += step_difference.abs();
                length[step.point as usize] += 1;
            }
        }
        let mut checked = 0;
        for c in 0..m.cells() {
            for p in ls.extra_ptr[c] as usize..ls.extra_ptr[c + 1] as usize {
                let want = phi[ls.extra_cell[p] as usize] - phi[c];
                // The path's sum of `length` terms, each rounded: (length)·ε of the sum of their magnitudes.
                assert!(
                    (walked[p] - want).abs() <= length[p] as f64 * f64::EPSILON * magnitude[p],
                    "cell {c}, vertex point {}: the path sums to {} against φ_v − φ_c = {want}",
                    ls.extra_cell[p],
                    walked[p]
                );
                checked += 1;
            }
        }
        assert!(checked > 0, "the walled wedge box has no vertex points");
    }

    /// Two boxes that touch only along an edge: a cell of one has a vertex point in the other that no chain of faces
    /// around the shared node joins it to, so the gradient refuses the mesh (its weight could not be carried by faces).
    #[test]
    fn boxes_touching_only_along_an_edge_are_refused() {
        use crate::testing::PATCH_OF_FACE;
        use fieldcraft_mesh::block::{Block, block};
        let edge_block = |x0: f64, z0: f64| Block {
            kind: ElementKind::Hex8,
            corners: [
                [x0, 0.0, z0],
                [x0 + 1.0, 0.0, z0],
                [x0 + 1.0, 2.0, z0],
                [x0, 2.0, z0],
                [x0, 0.0, z0 + 1.0],
                [x0 + 1.0, 0.0, z0 + 1.0],
                [x0 + 1.0, 2.0, z0 + 1.0],
                [x0, 2.0, z0 + 1.0],
            ],
            divisions: [1, 2, 1],
            bias: [1.0; 3],
            curves: Vec::new(),
        };
        let blocks: Vec<_> = [edge_block(0.0, 0.0), edge_block(1.0, 1.0)].iter().map(|b| block(b).expect("block")).collect();
        let m = Mesh::from_blocks(&blocks, ElementKind::Hex8, &[PATCH_OF_FACE; 2], &[], &crate::Limits::default()).expect("mesh");
        match LeastSquares::new(&m, &[false; 6]) {
            Err(Error::Invalid(message)) => assert!(message.contains("not joined"), "{message}"),
            _ => panic!("the mesh has a vertex point with no face path, which must be refused"),
        }
    }

    /// Without its z patches a periodic-x-y slab has no z direction in any stencil: refused.
    #[test]
    fn flat_stencil_is_refused() {
        let periodic = [Periodic { a: 5, b: 3, shift: [1.0, 0.0, 0.0] }, Periodic { a: 2, b: 4, shift: [0.0, 1.0, 0.0] }];
        let m = box_mesh(ElementKind::Hex8, [1.0, 1.0, 0.1], [4, 4, 1], &periodic);
        assert!(LeastSquares::new(&m, &[false, false, true, true, true, true]).is_err());
    }

    /// A Wedge6 box with walls on x and y (z periodic), interior nodes jittered.
    fn walled_wedge() -> Mesh {
        use crate::testing::{PATCH_OF_FACE, box_block, jitter};
        let (size, n) = ([1.0; 3], [4, 4, 3]);
        let mut bm = fieldcraft_mesh::block::block(&box_block(ElementKind::Wedge6, size, n)).expect("block");
        jitter(&mut bm, size, n, 0.2);
        let periodic = [Periodic { a: 0, b: 1, shift: [0.0, 0.0, 1.0] }];
        Mesh::from_block(&bm, ElementKind::Wedge6, PATCH_OF_FACE, &periodic, &crate::Limits::default()).expect("mesh")
    }

    /// Wall corner cells of a walled wedge box get vertex points, the gradient of a linear field stays exact on every
    /// cell, and a cell whose face stencil spans keeps its face stencil's bits.
    #[test]
    fn a_walled_wedge_corner_gets_vertex_points() {
        let m = walled_wedge();
        let none = [false; 6];
        let ls = LeastSquares::new(&m, &none).expect("walled wedge");
        let extended: Vec<usize> = (0..m.cells()).filter(|&c| !ls.extra(c).0.is_empty()).collect();
        assert_eq!(extended, vec![6, 25, 38, 57, 70, 89]);
        // Linear in x and y: z is periodic.
        let values: Vec<[f64; 1]> = m.centres().iter().map(|&x| [linear([x[0], x[1], 0.0])]).collect();
        let g = ls.gradient(&m, &values, &|_| [f64::NAN]).expect("gradient");
        for (c, gc) in g.iter().enumerate() {
            for (got, want) in gc[0].iter().zip([2.0, -3.0, 0.0]) {
                assert!((got - want).abs() <= 1e-12 * 3.0, "cell {c}: {:?}", gc[0]);
            }
        }
        // The other cells: the face-only normal matrix and sums, in the face order.
        for c in (0..m.cells()).filter(|c| !extended.contains(c)) {
            let mut g = [[0.0f64; 3]; 3];
            for_each_point(&m, &none, &none, c, |d| {
                add_outer(&mut g, weight(d)?, d);
                Ok(())
            })
            .expect("points");
            let want = inverse_of(&factor(&g, c).expect("spans"));
            for (a, b) in ls.inverse()[c].iter().flatten().zip(want.iter().flatten()) {
                assert_eq!(a.to_bits(), b.to_bits(), "cell {c}");
            }
            assert!(ls.extra(c).0.is_empty());
        }
    }

    /// The difference fit of the same box factorises, and only the same corner cells differ from the face-only matrix.
    #[test]
    fn a_walled_wedge_difference_fit_is_defined_at_corners() {
        let m = walled_wedge();
        let fit = DifferenceFit::new(&m, &[false; 6], &[true; 6]).expect("fit");
        assert_eq!(fit.inverse().len(), m.cells());
        let face_only: Vec<usize> = (0..m.cells()).filter(|&c| fit_inverse_faces(&m, c).is_err()).collect();
        assert_eq!(face_only, vec![6, 25, 38, 57, 70, 89]);
    }

    fn fit_inverse_faces(m: &Mesh, c: usize) -> Result<M3> {
        let mut g = [[0.0f64; 3]; 3];
        fit_faces(m, &[false; 6], (&[false; 6], &[false; 6]), c, false, |w, d| add_outer(&mut g, w, d))?;
        factor(&g, c)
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

    /// A fit whose include flags do not name every patch of the mesh it is applied to is refused, not read as "not included".
    #[test]
    fn a_fit_on_a_mesh_with_more_patches_is_refused() {
        let six = box_mesh(ElementKind::Hex8, [1.0; 3], [3, 3, 3], &[]);
        let fit = DifferenceFit::new(&six, &[false; 6], &[false; 6]).expect("fit");
        let block = crate::testing::box_block(ElementKind::Hex8, [1.0; 3], [3, 3, 3]);
        let bm = fieldcraft_mesh::block::block(&block).expect("block");
        let ten = Mesh::from_block(&bm, ElementKind::Hex8, [0, 1, 2, 3, 4, 9], &[], &crate::Limits::default()).expect("mesh");
        let r = vec![0.0; ten.faces().len()];
        let mut out = vec![[0.0; 3]; ten.cells()];
        assert!(matches!(fit.gradient_into(&ten, &r, &mut out), Err(Error::Invalid(_))));
        assert!(fit.gradient_into(&six, &vec![0.0; six.faces().len()], &mut vec![[0.0; 3]; six.cells()]).is_ok());
    }
}
