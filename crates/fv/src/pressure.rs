//! The pressure Helmholtz equation of the fractional step, A e = b, solved by Chebyshev iteration
//! with the line (block-tridiagonal Jacobi) preconditioner T of the lines of cells ([`crate::lines`]).
//! Chebyshev acceleration: Y. Saad, *Iterative Methods for Sparse Linear Systems*, 2nd ed., SIAM 2003,
//! §12.3 (Algorithm 12.1, rewritten with the difference d_k = x_{k+1} − x_k); line preconditioner:
//! D. J. Mavriplis, J. Comput. Phys. 145(1):141–165, 1998.
//!
//! The iteration count is fixed at set-up from the line bound ρ, so every solve runs the same sweeps.
//! The residual is in difference form (fixed_j x_j + Σ a_f (x_j − x_o)): the GPU's f32 kernels run the
//! same expressions, where neighbour differences are exact (gpu-design.md §1.4).

use std::ops::Range;

use crate::boundary::{Boundaries, Condition, receivers};
use crate::lines::{Lines, chebyshev_iterations, coupling, face_at};
use crate::mesh::{Mesh, Side};
use crate::{Error, Limits, Result};
use fieldcraft_parallel::for_each_mut;

/// Slots of one parallel task: the blocks are consecutive whole lines of about this many slots. Lines are
/// independent within a sweep, so the partition never changes the result; this many matches the step's cell blocks.
const SLOTS_PER_TASK: usize = 1024;

/// One unknown of the line solve, as a device backend stores it.
#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    pub cell: usize,
    /// M_c and the coefficients of faces to cells in no line and on pressure-outflow patches.
    pub fixed: f64,
    /// −a_f of the link to the previous slot of the line; 0 at a line's first slot.
    pub lower: f64,
    /// The Thomas multiplier and 1/d̂ of the slot.
    pub multiplier: f64,
    pub inv_pivot: f64,
    /// (slot, a_f) of each coupling that is not a link of the slot's line, in face order.
    pub laterals: Vec<(usize, f64)>,
}

/// The pressure solve over one set of lines: the matrix per slot (a slot is one unknown, in line
/// order), the factored line preconditioner and the fixed Chebyshev iteration count.
#[derive(Debug, Clone)]
pub struct LineSolve {
    /// Mesh cells: the length of `b` and `x`.
    cells: usize,
    /// Mesh cell of each slot.
    cell: Vec<usize>,
    /// M_c plus the coefficients of the faces that are not couplings: to cells in no line, and on
    /// pressure-outflow patches.
    fixed: Vec<f64>,
    /// Couplings of slot j: `cpl_slot`/`cpl_coeff` over `cpl_ptr[j]..cpl_ptr[j + 1]`.
    cpl_ptr: Vec<usize>,
    cpl_slot: Vec<usize>,
    cpl_coeff: Vec<f64>,
    /// Whether the coupling is a link of the slot's own line (the line solve carries it), not a lateral.
    cpl_link: Vec<bool>,
    /// −a_f of the link from slot j to the previous slot of its line; 0 at a line's first slot.
    e: Vec<f64>,
    /// Thomas multipliers: the unit lower factor's entry of slot j (0 at a line's first slot).
    m: Vec<f64>,
    /// 1 / d̂_j of the Thomas factor of the line.
    inv_dhat: Vec<f64>,
    /// Consecutive slot ranges of whole lines: one parallel task each.
    blocks: Vec<Range<usize>>,
    rho: f64,
    iterations: usize,
    /// (β, α) of each sweep, fixed with the count.
    coefficients: Vec<(f64, f64)>,
}

/// Scratch of one solve, sized for its [`LineSolve`]: the current and previous iterates, the residual
/// and the right-hand side, all in slot order.
#[derive(Debug, Clone)]
pub struct SolveWork {
    cur: Vec<f64>,
    prev: Vec<f64>,
    r: Vec<f64>,
    rhs: Vec<f64>,
}

impl SolveWork {
    pub fn new(solve: &LineSolve) -> SolveWork {
        let n = solve.unknowns();
        SolveWork { cur: vec![0.0; n], prev: vec![0.0; n], r: vec![0.0; n], rhs: vec![0.0; n] }
    }
}

impl LineSolve {
    /// The solve of the pressure matrix on the cells of `lines`, with mass `mass[c]` (M_c > 0) and
    /// `outflow[p]` marking the patches that hold a pressure. The count is k = `chebyshev_iterations`
    /// for the line bound and `tau`; `Error::Limit` above `max_iterations`.
    pub fn new(mesh: &Mesh, lines: &Lines, mass: &[f64], outflow: &[bool], tau: f64, max_iterations: usize) -> Result<LineSolve> {
        if outflow.len() != mesh.patches() {
            return Err(Error::Invalid(format!("{} outflow flags for {} patches", outflow.len(), mesh.patches())));
        }
        let rho = lines.bound(mesh, mass)?;
        let iterations = chebyshev_iterations(rho, tau, max_iterations)?;

        let mut slot_of: Vec<Option<usize>> = vec![None; mesh.cells()];
        let mut cell = Vec::new();
        for k in 0..lines.count() {
            for &c in lines.line(k) {
                let slot = cell.len();
                *slot_of.get_mut(c as usize).ok_or_else(|| internal(format!("cell {c} is missing")))? = Some(slot);
                cell.push(c as usize);
            }
        }
        let n = cell.len();

        let mut fixed = Vec::with_capacity(n);
        let mut cpl_ptr = Vec::with_capacity(n + 1);
        cpl_ptr.push(0);
        let mut cpl_slot = Vec::new();
        let mut cpl_coeff = Vec::new();
        let mut cpl_link = Vec::new();
        for &c in &cell {
            let own_links = lines.links_of(c)?;
            let mut diagonal = mass.get(c).copied().ok_or_else(|| internal(format!("cell {c} has no mass")))?;
            for &g in mesh.faces_of(c) {
                let face = face_at(mesh, g as usize)?;
                match face.other(c) {
                    Some(o) if o == c => {}
                    Some(o) => match slot_of.get(o).copied().flatten() {
                        Some(s) => {
                            cpl_slot.push(s);
                            cpl_coeff.push(coupling(g as usize, face.coeff)?);
                            cpl_link.push(own_links.contains(&Some(g)));
                        }
                        None => diagonal += coupling(g as usize, face.coeff)?,
                    },
                    None => {
                        if let Side::Patch(p) = face.side
                            && outflow.get(usize::from(p)) == Some(&true)
                        {
                            diagonal += coupling(g as usize, face.coeff)?;
                        }
                    }
                }
            }
            fixed.push(diagonal);
            cpl_ptr.push(cpl_slot.len());
        }

        let mut e = vec![0.0; n];
        let mut m = vec![0.0; n];
        let mut inv_dhat = vec![0.0; n];
        let mut first = 0;
        for k in 0..lines.count() {
            let line = lines.line(k);
            let links = lines.links(k);
            let mut prev_dhat = 0.0;
            for i in 0..line.len() {
                let j = first + i;
                let diag = cpl_coeff[cpl_ptr[j]..cpl_ptr[j + 1]].iter().fold(fixed[j], |d, a| d + a);
                let (ej, mj, dhat) = if i == 0 {
                    (0.0, 0.0, diag)
                } else {
                    let g = *links.get(i - 1).ok_or_else(|| internal(format!("link {} of line {k} is missing", i - 1)))?;
                    let ej = -coupling(g as usize, face_at(mesh, g as usize)?.coeff)?;
                    let mj = ej / prev_dhat;
                    (ej, mj, diag - mj * ej)
                };
                if !(dhat.is_finite() && dhat > 0.0) {
                    return Err(internal(format!("the line factor of slot {j} is {dhat}, not positive")));
                }
                e[j] = ej;
                m[j] = mj;
                inv_dhat[j] = 1.0 / dhat;
                prev_dhat = dhat;
            }
            first += line.len();
        }

        let mut blocks = Vec::new();
        let mut start = 0;
        let mut end = 0;
        for k in 0..lines.count() {
            end += lines.line(k).len();
            if end - start >= SLOTS_PER_TASK {
                blocks.push(start..end);
                start = end;
            }
        }
        if start < n {
            blocks.push(start..n);
        }

        let coefficients = sweep_coefficients(rho, iterations);
        Ok(LineSolve {
            cells: mesh.cells(),
            cell,
            fixed,
            cpl_ptr,
            cpl_slot,
            cpl_coeff,
            cpl_link,
            e,
            m,
            inv_dhat,
            blocks,
            rho,
            iterations,
            coefficients,
        })
    }

    /// The line bound ρ: the spectrum of T⁻¹A lies in [1 − ρ, 1 + ρ].
    pub fn rho(&self) -> f64 {
        self.rho
    }

    /// The Chebyshev iterations of every solve.
    pub fn iterations(&self) -> usize {
        self.iterations
    }

    /// The number of unknowns: the cells in lines.
    pub fn unknowns(&self) -> usize {
        self.cell.len()
    }

    /// Slot `slot`'s row of the matrix as a device backend stores it; None past the last slot.
    pub fn row(&self, slot: usize) -> Option<Row> {
        let (start, end) = (*self.cpl_ptr.get(slot)?, *self.cpl_ptr.get(slot + 1)?);
        let laterals = (start..end).filter(|&p| !self.cpl_link[p]).map(|p| (self.cpl_slot[p], self.cpl_coeff[p])).collect();
        Some(Row {
            cell: *self.cell.get(slot)?,
            fixed: *self.fixed.get(slot)?,
            lower: *self.e.get(slot)?,
            multiplier: *self.m.get(slot)?,
            inv_pivot: *self.inv_dhat.get(slot)?,
            laterals,
        })
    }

    /// (β, α) of each sweep, in order: x_{k+1} = x_k + β (x_k − x_{k−1}) + α T⁻¹(b − A x_k); the first is (0, 1).
    pub fn coefficients(&self) -> &[(f64, f64)] {
        &self.coefficients
    }

    /// x[c] for every unknown cell from b[c] (both mesh-cell indexed; other cells of `x` untouched).
    /// The iterate starts from zero; `Error::Invalid` on a length mismatch or a non-finite result.
    pub fn solve(&self, b: &[f64], x: &mut [f64], work: &mut SolveWork) -> Result<()> {
        if b.len() != self.cells || x.len() != self.cells {
            return Err(Error::Invalid(format!("{} right-hand side and {} solution values for {} cells", b.len(), x.len(), self.cells)));
        }
        let n = self.unknowns();
        if work.cur.len() != n || work.prev.len() != n || work.r.len() != n || work.rhs.len() != n {
            return Err(Error::Invalid(format!("the solve work is not sized for its {n} unknowns")));
        }
        for (slot, &c) in work.rhs.iter_mut().zip(&self.cell) {
            *slot = b.get(c).copied().ok_or_else(|| internal(format!("cell {c} has no right-hand side")))?;
        }
        let SolveWork { cur, prev, r, rhs } = work;
        cur.fill(0.0);
        prev.fill(0.0);
        for &coef in &self.coefficients {
            {
                let mut tasks = Vec::with_capacity(self.blocks.len());
                let mut next_rest: &mut [f64] = prev.as_mut_slice();
                let mut r_rest: &mut [f64] = r.as_mut_slice();
                for range in &self.blocks {
                    if range.len() > next_rest.len() || range.len() > r_rest.len() {
                        return Err(internal("the blocks do not cover the unknowns".into()));
                    }
                    let (next_part, next_tail) = next_rest.split_at_mut(range.len());
                    let (r_part, r_tail) = r_rest.split_at_mut(range.len());
                    tasks.push((next_part, r_part, range.clone()));
                    next_rest = next_tail;
                    r_rest = r_tail;
                }
                let current: &[f64] = cur.as_slice();
                let rhs: &[f64] = rhs.as_slice();
                for_each_mut(&mut tasks, |_, task| {
                    let (next, r, range) = task;
                    self.sweep(range.clone(), current, rhs, coef, next, r);
                });
            }
            std::mem::swap(cur, prev);
        }
        if !cur.iter().all(|v| v.is_finite()) {
            return Err(Error::Invalid("the pressure solve gave a value that is not finite".into()));
        }
        for (&c, &v) in self.cell.iter().zip(cur.iter()) {
            *x.get_mut(c).ok_or_else(|| internal(format!("cell {c} is missing")))? = v;
        }
        Ok(())
    }

    /// One sweep over the slots of `range` (whole lines), writing x_{k+1} into `next` (which holds
    /// x_{k−1} on entry): residual, line solve in `r`, then the Chebyshev update with (β, α).
    fn sweep(&self, range: Range<usize>, cur: &[f64], rhs: &[f64], (beta, alpha): (f64, f64), next: &mut [f64], r: &mut [f64]) {
        let start = range.start;
        let len = range.len();
        for i in 0..len {
            let j = start + i;
            let x = cur[j];
            let mut ax = self.fixed[j] * x;
            for p in self.cpl_ptr[j]..self.cpl_ptr[j + 1] {
                ax += self.cpl_coeff[p] * (x - cur[self.cpl_slot[p]]);
            }
            r[i] = rhs[j] - ax;
        }
        // Thomas on each line: the multiplier is 0 at a line's first slot, so the forward step reads
        // no slot of the previous line.
        for i in 1..len {
            let j = start + i;
            r[i] -= self.m[j] * r[i - 1];
        }
        for i in (0..len).rev() {
            let j = start + i;
            let above = if i + 1 < len { self.e[j + 1] * r[i + 1] } else { 0.0 };
            r[i] = (r[i] - above) * self.inv_dhat[j];
        }
        for i in 0..len {
            let x = cur[start + i];
            next[i] = x + beta * (x - next[i]) + alpha * r[i];
        }
    }
}

/// Each cell's pressure mass 4V/(c²Δt²).
pub fn mass(mesh: &Mesh, sound_speed: f64, dt: f64) -> Vec<f64> {
    let per_volume = 4.0 / (sound_speed * sound_speed * dt * dt);
    mesh.volumes().iter().map(|v| per_volume * v).collect()
}

/// The zone's line solve from its mesh and boundaries: its walks and mass ([`zone_lines`]), pressure held on the
/// outflow patches.
pub fn for_zone(mesh: &Mesh, boundaries: &Boundaries, sound_speed: f64, dt: f64, tau: f64, limits: &Limits) -> Result<(Lines, LineSolve)> {
    let (lines, mass) = zone_lines(mesh, boundaries, sound_speed, dt, limits)?;
    let solve = LineSolve::new(mesh, &lines, &mass, &boundaries.pressure_given(), tau, limits.max_solve_iterations)?;
    Ok((lines, solve))
}

/// The zone's walks and mass: lines from the wall patches with the receivers of the port patches left out, mass
/// 4V/(c²Δt²) per cell. `Error::Invalid` unless the speed of sound and the time step are positive and finite.
pub fn zone_lines(mesh: &Mesh, boundaries: &Boundaries, sound_speed: f64, dt: f64, limits: &Limits) -> Result<(Lines, Vec<f64>)> {
    let positive = |v: f64| v.is_finite() && v > 0.0;
    if !(positive(sound_speed) && positive(dt)) {
        return Err(Error::Invalid(format!("the speed of sound {sound_speed} and the time step {dt} must be positive and finite")));
    }
    let mut walls = Vec::with_capacity(mesh.patches());
    for p in 0..mesh.patches() {
        let patch = u16::try_from(p).map_err(|_| internal(format!("patch {p} does not fit a patch index")))?;
        walls.push(matches!(boundaries.condition(patch), Some(Condition::Wall { .. })));
    }
    let excluded = receivers(mesh, &boundaries.ports())?;
    let lines = Lines::new(mesh, &walls, &excluded, limits.max_line_cells)?;
    Ok((lines, mass(mesh, sound_speed, dt)))
}

/// The (β, α) of `iterations` Chebyshev sweeps on [1 − ρ, 1 + ρ] (Saad 2003, Algorithm 12.1, without the direction vector).
fn sweep_coefficients(rho: f64, iterations: usize) -> Vec<(f64, f64)> {
    // θ = 1 and δ = ρ, the centre and half-width of the interval; σ = θ/δ.
    let mut out = Vec::with_capacity(iterations);
    let mut w_prev = rho;
    for s in 1..=iterations {
        let coef = if s == 1 {
            (0.0, 1.0)
        } else {
            let sigma = 1.0 / rho;
            let w = 1.0 / (2.0 * sigma - w_prev);
            let coef = (w * w_prev, 2.0 * w / rho);
            w_prev = w;
            coef
        };
        out.push(coef);
    }
    out
}

fn internal(message: String) -> Error {
    Error::Internal(message)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Limits;
    use crate::boundary::receivers;
    use crate::mesh::Periodic;
    use crate::testing::{box_block, box_mesh, jittered_box, mesh_of};
    use fieldcraft_model::ElementKind;
    use fieldcraft_solver::cholesky::{Factor, UpperColumns};
    use fieldcraft_solver::eigen::symmetric_eigen;
    use fieldcraft_solver::sparse::Csr;
    use std::collections::BTreeMap;
    use std::f64::consts::PI;

    /// Patch flags of the six test patches, `set` marking the patches.
    fn flags(set: &[usize]) -> [bool; 6] {
        let mut f = [false; 6];
        for &p in set {
            f[p] = true;
        }
        f
    }

    /// M_c = 4 V_c / Δt² (c = 1), as the zone's mass.
    fn mass_of(mesh: &Mesh, dt: f64) -> Vec<f64> {
        mesh.volumes().iter().map(|v| 4.0 * v / (dt * dt)).collect()
    }

    /// The pressure matrix on the cells that are not receivers, assembled as `Zone::new` assembles it;
    /// rows in cell order.
    fn assemble(mesh: &Mesh, excluded: &[bool], outflow: &[bool], mass: &[f64]) -> (Vec<usize>, Csr) {
        let cells: Vec<usize> = (0..mesh.cells()).filter(|&c| !excluded[c]).collect();
        let mut row = vec![None; mesh.cells()];
        for (r, &c) in cells.iter().enumerate() {
            row[c] = Some(r);
        }
        let mut entries: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); cells.len()];
        for (r, &c) in cells.iter().enumerate() {
            let mut diagonal = mass[c];
            for &f in mesh.faces_of(c) {
                let face = &mesh.faces()[f as usize];
                match face.other(c) {
                    Some(o) if o == c => {}
                    Some(o) => {
                        diagonal += face.coeff;
                        if let Some(ro) = row[o] {
                            *entries[r].entry(ro).or_insert(0.0) -= face.coeff;
                        }
                    }
                    None if matches!(face.side, Side::Patch(p) if outflow[usize::from(p)]) => diagonal += face.coeff,
                    None => {}
                }
            }
            *entries[r].entry(r).or_insert(0.0) += diagonal;
        }
        let (mut ptr, mut idx, mut val) = (vec![0], Vec::new(), Vec::new());
        for e in &entries {
            for (&c, &v) in e {
                idx.push(c);
                val.push(v);
            }
            ptr.push(idx.len());
        }
        (cells.clone(), Csr { n: cells.len(), ptr, idx, val })
    }

    /// The direct solve of the assembled matrix: the oracle.
    fn cholesky_solve(a: &Csr, rhs: &[f64]) -> Vec<f64> {
        let factor = Factor::new(&UpperColumns::from_symmetric(a), usize::MAX).expect("factor");
        let mut x = rhs.to_vec();
        factor.solve(&mut x).expect("solve");
        x
    }

    /// ‖v‖_A = √(vᵀAv).
    fn energy(a: &Csr, v: &[f64]) -> f64 {
        let mut s = 0.0;
        for (r, &vr) in v.iter().enumerate() {
            let (idx, val) = a.row(r);
            let av: f64 = idx.iter().zip(val).map(|(&c, &w)| w * v[c]).sum();
            s += vr * av;
        }
        s.sqrt()
    }

    /// γ_m = m u/(1 − m u), u = 2⁻⁵³: the bound on m successive f64 roundings (N. J. Higham, Accuracy and Stability of
    /// Numerical Algorithms, 2nd ed., SIAM 2002, §3.1).
    fn gamma(m: usize) -> f64 {
        let mu = m as f64 * f64::EPSILON / 2.0;
        mu / (1.0 - mu)
    }

    /// The roundings along a row of the residual and the Thomas solve: a product and a difference per coupling, the
    /// diagonal term, and Thomas's four per slot (Higham §9.6), for the row with the most couplings.
    fn row_roundings(a: &Csr) -> usize {
        (0..a.n).map(|r| a.row(r).0.len()).max().unwrap_or(0) * 2 + 1 + 4
    }

    /// λ_min(A), λ_max(A) and ‖|A|‖₂ of the assembled SPD matrix (dense eigenvalues: the test meshes have ≤ 144 unknowns).
    fn norms(a: &Csr) -> (f64, f64, f64) {
        let n = a.n;
        let (mut dense, mut abs) = (vec![0.0; n * n], vec![0.0; n * n]);
        for r in 0..n {
            let (idx, val) = a.row(r);
            for (&c, &v) in idx.iter().zip(val) {
                dense[r * n + c] = v;
                abs[r * n + c] = v.abs();
            }
        }
        let (lambda, _) = symmetric_eigen(&dense, n).expect("eigenvalues");
        let (lambda_abs, _) = symmetric_eigen(&abs, n).expect("eigenvalues");
        (lambda[0], lambda[n - 1], lambda_abs[n - 1])
    }

    /// y = A x with the assembled matrix, and |A||x|.
    fn product(a: &Csr, x: &[f64]) -> (Vec<f64>, Vec<f64>) {
        (0..a.n)
            .map(|r| {
                let (idx, val) = a.row(r);
                idx.iter().zip(val).fold((0.0, 0.0), |(y, m), (&c, &v)| (y + v * x[c], m + v.abs() * x[c].abs()))
            })
            .unzip()
    }

    /// A manufactured solve: x* fixed, b = A x* in f64, the line solve of b at `tau`; returns the relative 2-norm error
    /// against x* and its bound √κ₂(A)·2q^k + ‖A⁻¹‖₂‖|A|‖₂·γ_m·(1 + 1/(1 − ρ)): the algebraic error of k Chebyshev steps in
    /// the energy norm (≤ 2q^k ‖x*‖_A), the rounding of b, and the limiting accuracy of a stationary iteration whose
    /// preconditioned contraction is ρ (Higham §7.1 and §17.2).
    fn manufactured(case: &Case, dt: f64, tau: f64) -> (f64, usize, f64, f64) {
        let mass = mass_of(&case.mesh, dt);
        let (cells, a) = assemble(&case.mesh, &case.excluded, &case.outflow, &mass);
        let exact = lcg_rhs(a.n);
        let (b_rows, _) = product(&a, &exact);
        let mut b = vec![0.0; case.mesh.cells()];
        for (r, &c) in cells.iter().enumerate() {
            b[c] = b_rows[r];
        }
        let (rho, k, x) = line_solution(case, dt, &b, tau);
        let norm = |v: &mut dyn Iterator<Item = f64>| v.map(|e| e * e).sum::<f64>().sqrt();
        let error = norm(&mut cells.iter().zip(&exact).map(|(&c, &e)| x[c] - e)) / norm(&mut exact.iter().copied());
        let (lambda_min, lambda_max, abs) = norms(&a);
        let s = (lambda_max / lambda_min).sqrt();
        let q = if rho == 0.0 {
            0.0
        } else {
            let r = ((1.0 + rho) / (1.0 - rho)).sqrt();
            (r - 1.0) / (r + 1.0)
        };
        let bound = s * 2.0 * q.powi(k as i32) + abs / lambda_min * gamma(row_roundings(&a)) * (1.0 + 1.0 / (1.0 - rho));
        (rho, k, error, bound)
    }

    /// Uniform pseudo-random values in [−1, 1] from a fixed seed (the LCG of `testing::jitter`).
    fn lcg_rhs(n: usize) -> Vec<f64> {
        let mut s: u64 = 1;
        (0..n)
            .map(|_| {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                2.0 * ((s >> 11) as f64 / (1u64 << 53) as f64) - 1.0
            })
            .collect()
    }

    fn smooth_rhs(mesh: &Mesh) -> Vec<f64> {
        mesh.centres().iter().map(|p| (2.0 * PI * p[0]).sin() * (2.0 * PI * p[1]).cos()).collect()
    }

    /// A test mesh with its wall patches and its receivers.
    struct Case {
        mesh: Mesh,
        walls: [bool; 6],
        excluded: Vec<bool>,
        outflow: [bool; 6],
    }

    fn cases() -> Vec<(&'static str, Case)> {
        let mut thin = box_block(ElementKind::Hex8, [1.0, 1.0, 0.2], [4, 4, 8]);
        thin.bias = [1.0, 1.0, 8.0];
        let periodic = [Periodic { a: 5, b: 3, shift: [1.0, 0.0, 0.0] }, Periodic { a: 2, b: 4, shift: [0.0, 1.0, 0.0] }];
        let thin = mesh_of(&thin, &periodic);
        let thin_excluded = vec![false; thin.cells()];
        let jittered = jittered_box(ElementKind::Hex8, [1.0, 1.0, 1.0], [4, 4, 4], 0.2);
        let jittered_excluded = vec![false; jittered.cells()];
        let wedges = box_mesh(ElementKind::Wedge6, [1.0, 1.0, 1.0], [3, 3, 4], &[]);
        let wedges_excluded = vec![false; wedges.cells()];
        let receivers_mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [3, 3, 6], &[]);
        let receivers_excluded = receivers(&receivers_mesh, &[1]).expect("receivers");
        vec![
            ("thin periodic", Case { mesh: thin, walls: flags(&[0, 1]), excluded: thin_excluded, outflow: flags(&[]) }),
            ("jittered hex", Case { mesh: jittered, walls: flags(&[0]), excluded: jittered_excluded, outflow: flags(&[]) }),
            ("wedges", Case { mesh: wedges, walls: flags(&[0]), excluded: wedges_excluded, outflow: flags(&[]) }),
            ("receivers and outflow", Case { mesh: receivers_mesh, walls: flags(&[0]), excluded: receivers_excluded, outflow: flags(&[4]) }),
        ]
    }

    /// The line solve's x (mesh-cell indexed), its ρ and its k.
    fn line_solution(case: &Case, dt: f64, b: &[f64], tau: f64) -> (f64, usize, Vec<f64>) {
        let mesh = &case.mesh;
        let mass = mass_of(mesh, dt);
        let lines = Lines::new(mesh, &case.walls, &case.excluded, 1024).expect("lines");
        let solve = LineSolve::new(mesh, &lines, &mass, &case.outflow, tau, Limits::MAX_SOLVE_ITERATIONS).expect("solve set-up");
        let mut work = SolveWork::new(&solve);
        let mut x = vec![0.0; mesh.cells()];
        solve.solve(b, &mut x, &mut work).expect("solve");
        (solve.rho(), solve.iterations(), x)
    }

    /// The line solve against the Cholesky oracle: the energy-norm error ratio and the largest
    /// entry error relative to the largest oracle entry.
    fn compare(case: &Case, dt: f64, b: &[f64], tau: f64) -> (f64, usize, f64, f64) {
        let (rho, k, x) = line_solution(case, dt, b, tau);
        let mass = mass_of(&case.mesh, dt);
        let (cells, a) = assemble(&case.mesh, &case.excluded, &case.outflow, &mass);
        let exact = cholesky_solve(&a, &cells.iter().map(|&c| b[c]).collect::<Vec<_>>());
        let err: Vec<f64> = cells.iter().zip(&exact).map(|(&c, &e)| x[c] - e).collect();
        let scale = exact.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        let worst = err.iter().fold(0.0, |m: f64, v| m.max(v.abs())) / scale;
        (rho, k, energy(&a, &err) / energy(&a, &exact), worst)
    }

    #[test]
    fn two_columns_preserve_a_constant_field() {
        let mesh = box_mesh(ElementKind::Hex8, [20.0, 1.0, 1024.0], [2, 1, 1024], &[]);
        let mass = vec![10.0; mesh.cells()];
        let tau = 1e-8;
        for (left, expected) in [(false, [1024, 512]), (true, [512, 1024])] {
            let excluded: Vec<_> = mesh.centres().iter().map(|p| (p[0] < 10.0) == left && p[2] > 512.0).collect();
            let lines = Lines::new(&mesh, &flags(&[0]), &excluded, Limits::MAX_LINE_CELLS).expect("lines");
            let lengths: Vec<_> = (0..lines.count()).map(|k| lines.line(k).len()).collect();
            assert_eq!(lengths, expected);
            let solve = LineSolve::new(&mesh, &lines, &mass, &[false; 6], tau, Limits::MAX_SOLVE_ITERATIONS).expect("solve set-up");

            // A constant cancels the active neighbour differences. Faces against excluded cells retain their diagonal.
            let (cells, a) = assemble(&mesh, &excluded, &[false; 6], &mass);
            let (rows, _) = product(&a, &vec![1.0; a.n]);
            let mut rhs = vec![0.0; mesh.cells()];
            for (&c, b) in cells.iter().zip(rows) {
                rhs[c] = b;
            }
            let mut x = vec![0.0; mesh.cells()];
            fieldcraft_parallel::with_threads(1, || solve.solve(&rhs, &mut x, &mut SolveWork::new(&solve))).expect("solve");
            let error = cells.iter().map(|&c| (x[c] - 1.0).abs()).fold(0.0, f64::max);
            eprintln!("lines {lengths:?}, blocks {:?}, max absolute error {error:e}", solve.blocks);
            assert!(error < tau, "constant field lost for line lengths {lengths:?}");
            if left {
                assert_eq!(solve.blocks.len(), 1);
                assert_eq!(solve.blocks[0], 0..1536);
            } else {
                assert_eq!(solve.blocks, [0..1024, 1024..1536]);
            }
        }
    }

    #[test]
    fn singleton_lines_fill_tasks_and_a_partial_tail() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [200, 200, 1], &[]);
        let mass = mass_of(&mesh, 0.25);
        let build = |excluded| {
            let lines = Lines::new(&mesh, &[false; 6], &vec![excluded; mesh.cells()], Limits::MAX_LINE_CELLS).expect("lines");
            LineSolve::new(&mesh, &lines, &mass, &[false; 6], 1e-8, Limits::MAX_SOLVE_ITERATIONS).expect("solve set-up")
        };
        assert!(build(true).blocks.is_empty());
        let solve = build(false);
        let expected: Vec<_> = (0..mesh.cells()).step_by(1024).map(|start| start..(start + 1024).min(mesh.cells())).collect();
        assert_eq!(solve.blocks, expected);
        eprintln!("{} tasks, last {:?}", solve.blocks.len(), solve.blocks.last());

        let rhs = lcg_rhs(mesh.cells());
        let run = |threads| {
            let mut x = vec![0.0; mesh.cells()];
            fieldcraft_parallel::with_threads(threads, || solve.solve(&rhs, &mut x, &mut SolveWork::new(&solve))).expect("solve");
            x
        };
        let one = run(1);
        for threads in [4, 16] {
            for (c, (p, q)) in one.iter().zip(run(threads)).enumerate() {
                assert_eq!(p.to_bits(), q.to_bits(), "cell {c} differs between 1 and {threads} threads");
            }
        }
    }

    #[test]
    fn the_error_falls_below_tau() {
        for (name, case) in cases() {
            for dt in [0.25, 1.0] {
                let rhs = [lcg_rhs(case.mesh.cells()), smooth_rhs(&case.mesh)];
                for b in &rhs {
                    for tau in [1e-4, 1e-8] {
                        let (rho, k, ratio, _) = compare(&case, dt, b, tau);
                        eprintln!("{name}: dt {dt} tau {tau:e}: rho {rho:.6} k {k} energy ratio {ratio:.3e}");
                        assert!(ratio <= tau, "{name}: dt {dt} tau {tau:e}: energy ratio {ratio:e}");
                    }
                }
            }
        }
    }

    /// At f64's unit round-off the solve reaches the accuracy its rounding allows, within the bound `manufactured` derives.
    #[test]
    fn full_precision_reaches_rounding() {
        let tau = f64::EPSILON / 2.0;
        for (name, case) in cases() {
            for dt in [0.25, 1.0] {
                let (rho, k, error, bound) = manufactured(&case, dt, tau);
                eprintln!("{name}: dt {dt}: rho {rho:.6} k {k} error {error:.3e} bound {bound:.3e} ratio {:.3}", error / bound);
                assert!(error <= bound, "{name}: dt {dt}: error {error:e} above {bound:e}");
            }
        }
    }

    /// One line holding every cell: ρ = 0, one sweep, and the Thomas solve's accuracy (`manufactured`'s bound with q = 0).
    #[test]
    fn one_line_is_exact_in_one_step() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [1, 1, 6], &[]);
        let case = Case { excluded: vec![false; mesh.cells()], mesh, walls: flags(&[0]), outflow: flags(&[]) };
        let (rho, k, error, bound) = manufactured(&case, 0.25, 1e-8);
        assert_eq!((rho, k), (0.0, 1));
        eprintln!("one line: error {error:.3e} bound {bound:.3e}");
        assert!(error <= bound, "error {error:e} above {bound:e}");
    }

    #[test]
    fn results_do_not_depend_on_threads() {
        let (name, case) = cases().swap_remove(0);
        let b = lcg_rhs(case.mesh.cells());
        let one = fieldcraft_parallel::with_threads(1, || line_solution(&case, 0.25, &b, 1e-8).2);
        let four = fieldcraft_parallel::with_threads(4, || line_solution(&case, 0.25, &b, 1e-8).2);
        for (c, (p, q)) in one.iter().zip(&four).enumerate() {
            assert_eq!(p.to_bits(), q.to_bits(), "{name}: cell {c} differs between 1 and 4 threads");
        }
    }

    #[test]
    fn refusals() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [3, 4, 5], &[]);
        let excluded = vec![false; mesh.cells()];
        let lines = Lines::new(&mesh, &flags(&[0]), &excluded, 1024).expect("lines");
        let mass = mass_of(&mesh, 0.25);
        let outflow = flags(&[]);
        let solve = LineSolve::new(&mesh, &lines, &mass, &outflow, 1e-8, Limits::MAX_SOLVE_ITERATIONS).expect("solve set-up");
        let mut work = SolveWork::new(&solve);
        let n = mesh.cells();
        let mut x = vec![0.0; n];
        let b = lcg_rhs(n);
        assert!(matches!(solve.solve(&b[..n - 1], &mut x, &mut work), Err(Error::Invalid(_))));
        assert!(matches!(solve.solve(&b, &mut x[..n - 1], &mut work), Err(Error::Invalid(_))));
        let mut nan = b.clone();
        nan[0] = f64::NAN;
        assert!(matches!(solve.solve(&nan, &mut x, &mut work), Err(Error::Invalid(_))));
        let other = LineSolve::new(&mesh, &lines, &mass, &outflow, 1e-2, Limits::MAX_SOLVE_ITERATIONS).expect("solve set-up");
        let mut small = SolveWork::new(&other);
        let single = Lines::new(&mesh, &flags(&[0]), &vec![true; n], 1024).expect("lines");
        let empty = LineSolve::new(&mesh, &single, &mass, &outflow, 1e-8, Limits::MAX_SOLVE_ITERATIONS).expect("solve set-up");
        assert!(matches!(empty.solve(&b, &mut x, &mut small), Err(Error::Invalid(_))));
        assert!(matches!(LineSolve::new(&mesh, &lines, &mass, &outflow, 1e-8, 1), Err(Error::Limit(_))));
        assert!(matches!(LineSolve::new(&mesh, &lines, &mass, &flags(&[])[..5], 1e-8, 10), Err(Error::Invalid(_))));
    }

    /// The rows' products y = A x (their sum of couplings over the lines' links and laterals) equal the assembled matrix.
    #[test]
    fn rows_are_the_matrix() {
        for (name, case) in cases() {
            let mesh = &case.mesh;
            let mass = mass_of(mesh, 0.25);
            let lines = Lines::new(mesh, &case.walls, &case.excluded, Limits::MAX_LINE_CELLS).expect("lines");
            let solve = LineSolve::new(mesh, &lines, &mass, &case.outflow, 1e-8, Limits::MAX_SOLVE_ITERATIONS).expect("solve set-up");
            let (cells, a) = assemble(mesh, &case.excluded, &case.outflow, &mass);
            let x_cell = lcg_rhs(mesh.cells());

            let rows: Vec<Row> = (0..solve.unknowns()).map(|s| solve.row(s).expect("row")).collect();
            assert!(solve.row(solve.unknowns()).is_none(), "{name}: a row past the last slot");
            let x: Vec<f64> = rows.iter().map(|r| x_cell[r.cell]).collect();
            let mut slot_of = vec![usize::MAX; mesh.cells()];
            for (s, r) in rows.iter().enumerate() {
                slot_of[r.cell] = s;
                assert_eq!(r.multiplier.to_bits(), solve.m[s].to_bits(), "{name}: slot {s} multiplier");
                assert_eq!(r.inv_pivot.to_bits(), solve.inv_dhat[s].to_bits(), "{name}: slot {s} inverse pivot");
            }

            let mut y_rows = vec![0.0; rows.len()];
            for (j, r) in rows.iter().enumerate() {
                let mut y = r.fixed * x[j];
                for &(s, coeff) in &r.laterals {
                    y += coeff * (x[j] - x[s]);
                }
                if j > 0 {
                    y += -r.lower * (x[j] - x[j - 1]);
                }
                if let Some(next) = rows.get(j + 1).filter(|n| n.lower != 0.0) {
                    y += -next.lower * (x[j] - x[j + 1]);
                }
                y_rows[j] = y;
            }

            let x_rows: Vec<f64> = cells.iter().map(|&c| x_cell[c]).collect();
            let (y_matrix, magnitude) = product(&a, &x_rows);
            // Two summation orders of one row: each within γ_m (|A||x|)_j of the exact product (Higham §3.5).
            let m = row_roundings(&a);
            for (row, &c) in cells.iter().enumerate() {
                let s = slot_of[c];
                assert!(s != usize::MAX, "{name}: cell {c} has no slot");
                let diff = (y_matrix[row] - y_rows[s]).abs();
                assert!(diff <= 2.0 * gamma(m) * magnitude[row], "{name}: cell {c}: rows {} against matrix {}", y_rows[s], y_matrix[row]);
            }
        }
    }

    /// A single line of one column: ρ = 0 and one sweep, the first being the unit Richardson step.
    #[test]
    fn coefficients_are_the_sweeps() {
        for (name, case) in cases() {
            let mass = mass_of(&case.mesh, 0.25);
            let lines = Lines::new(&case.mesh, &case.walls, &case.excluded, Limits::MAX_LINE_CELLS).expect("lines");
            let solve = LineSolve::new(&case.mesh, &lines, &mass, &case.outflow, 1e-8, Limits::MAX_SOLVE_ITERATIONS).expect("solve set-up");
            let coefficients = solve.coefficients();
            assert_eq!(coefficients.len(), solve.iterations(), "{name}");
            assert_eq!(coefficients[0], (0.0, 1.0), "{name}");
        }
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [1, 1, 6], &[]);
        let excluded = vec![false; mesh.cells()];
        let lines = Lines::new(&mesh, &flags(&[0]), &excluded, Limits::MAX_LINE_CELLS).expect("lines");
        let solve = LineSolve::new(&mesh, &lines, &mass_of(&mesh, 0.25), &flags(&[]), 1e-8, Limits::MAX_SOLVE_ITERATIONS).expect("solve set-up");
        assert_eq!(solve.rho(), 0.0);
        assert_eq!(solve.coefficients(), &[(0.0, 1.0)]);
    }

    /// A zone's solve is the one built from its lines and mass by hand.
    #[test]
    fn for_zone_builds_the_same_solve() {
        let (_, case) = cases().swap_remove(0);
        let mesh = &case.mesh;
        let boundaries = Boundaries::new(mesh, vec![(0, Condition::wall([0.0; 3])), (1, Condition::wall([0.0; 3]))]).expect("boundaries");
        let (lines, zone) = for_zone(mesh, &boundaries, 1.0, 0.25, 1e-8, &Limits::default()).expect("zone");
        let hand_lines = Lines::new(mesh, &flags(&[0, 1]), &case.excluded, Limits::MAX_LINE_CELLS).expect("lines");
        assert_eq!(lines.count(), hand_lines.count());
        let hand = LineSolve::new(mesh, &hand_lines, &mass_of(mesh, 0.25), &boundaries.pressure_given(), 1e-8, Limits::MAX_SOLVE_ITERATIONS)
            .expect("solve set-up");
        assert_eq!(zone.rho(), hand.rho());
        assert_eq!(zone.iterations(), hand.iterations());
        assert_eq!(zone.unknowns(), hand.unknowns());
        assert!(matches!(for_zone(mesh, &boundaries, 0.0, 0.25, 1e-8, &Limits::default()), Err(Error::Invalid(_))));
    }
}
