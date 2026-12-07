//! Lines of cells for the line (block-tridiagonal Jacobi) preconditioner of the pressure equation on
//! stretched meshes: implicit lines run from each wall through the stretched layers (D. J. Mavriplis,
//! "Multigrid strategies for viscous flow solvers on anisotropic unstructured meshes", J. Comput. Phys.
//! 145(1):141–165, 1998). The line bound ρ and the Chebyshev iteration count follow Y. Saad, *Iterative
//! Methods for Sparse Linear Systems*, 2nd ed., SIAM 2003, §12.3 (Algorithm 12.1). Lines may then be trimmed
//! to the links the bound needs (`Lines::trimmed`).

use crate::mesh::{Face, Mesh, Side};
use crate::{Error, Result};

/// Marks the last cell of a line in `links`.
const NO_LINK: u32 = u32::MAX;

/// Lines of cells, each a walk of face-to-face neighbours (`cells`, cut into lines by `ptr`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Lines {
    ptr: Vec<usize>,
    cells: Vec<u32>,
    /// `links[j]`: the face from `cells[j]` to `cells[j + 1]` in the same line; `NO_LINK` at a line's end.
    links: Vec<u32>,
    /// Per mesh cell: its index into `cells`, `NO_LINK` when in no line.
    slot: Vec<u32>,
    /// Per mesh cell: its line, `NO_LINK` when in no line.
    line: Vec<u32>,
}

/// Builds the lines one walk at a time: a cell is available until a line takes it.
struct Builder {
    lines: Lines,
    available: Vec<bool>,
}

fn id(i: usize) -> Result<u32> {
    u32::try_from(i).map_err(|_| Error::Limit(format!("{i} exceeds the 32-bit index range")))
}

pub(crate) fn face_at(mesh: &Mesh, f: usize) -> Result<&Face> {
    mesh.faces().get(f).ok_or_else(|| Error::Internal(format!("face {f} is missing")))
}

impl Builder {
    fn is_available(&self, cell: usize) -> bool {
        self.available.get(cell) == Some(&true)
    }

    /// Appends `cell` to the open line.
    fn push(&mut self, cell: usize) -> Result<()> {
        let l = &mut self.lines;
        if cell >= self.available.len() {
            return Err(Error::Internal(format!("cell {cell} is missing")));
        }
        l.slot[cell] = id(l.cells.len())?;
        l.line[cell] = id(l.ptr.len().saturating_sub(1))?;
        self.available[cell] = false;
        l.cells.push(id(cell)?);
        l.links.push(NO_LINK);
        Ok(())
    }

    fn close(&mut self) {
        self.lines.ptr.push(self.lines.cells.len());
    }

    /// Walks from the wall face `first` through the cells opposite each other, closing a line at
    /// `max_line_cells` cells. Each step claims a cell, so the walk ends.
    fn walk(&mut self, mesh: &Mesh, first: usize, max_line_cells: usize) -> Result<()> {
        let start = face_at(mesh, first)?.owner as usize;
        self.push(start)?;
        let mut count = 1;
        let (mut c, mut from) = (start, first);
        while let Some(g) = mesh.opposite(c, from) {
            let face = face_at(mesh, g)?;
            if face.is_self_periodic() {
                break;
            }
            let Some(n) = face.other(c) else { break };
            if !self.is_available(n) {
                break;
            }
            if count == max_line_cells {
                self.close();
                count = 0;
            } else if let Some(last) = self.lines.links.last_mut() {
                *last = id(g)?;
            }
            self.push(n)?;
            count += 1;
            c = n;
            from = g;
        }
        self.close();
        Ok(())
    }
}

/// The pressure coupling a_f of a face in a line bound must be positive: `Mesh::new` refuses d·S ≤ 0.
pub(crate) fn coupling(face: usize, coeff: f64) -> Result<f64> {
    if coeff.is_finite() && coeff > 0.0 {
        Ok(coeff)
    } else {
        Err(Error::Invalid(format!("face {face}: the pressure coupling a_f = {coeff} is not positive; the line bound needs a_f > 0")))
    }
}

impl Lines {
    /// Lines from the wall faces: `walls[p]` marks the wall patches; cells with `excluded[c]` (receivers)
    /// are in no line. Walls are walked in patch order, faces in face order; a walk longer than
    /// `max_line_cells` is split into consecutive lines.
    pub fn new(mesh: &Mesh, walls: &[bool], excluded: &[bool], max_line_cells: usize) -> Result<Lines> {
        if walls.len() < mesh.patches() {
            return Err(Error::Invalid(format!("{} wall flags for {} patches", walls.len(), mesh.patches())));
        }
        if excluded.len() != mesh.cells() {
            return Err(Error::Invalid(format!("{} receiver flags for {} cells", excluded.len(), mesh.cells())));
        }
        if max_line_cells == 0 {
            return Err(Error::Invalid("a line holds at least one cell".into()));
        }
        let mut wall_faces: Vec<Vec<usize>> = vec![Vec::new(); mesh.patches()];
        for (f, face) in mesh.faces().iter().enumerate() {
            if let Side::Patch(p) = face.side {
                wall_faces.get_mut(usize::from(p)).ok_or_else(|| Error::Internal(format!("patch {p} is missing")))?.push(f);
            }
        }
        let cells = mesh.cells();
        let mut b = Builder {
            lines: Lines { ptr: vec![0], cells: Vec::new(), links: Vec::new(), slot: vec![NO_LINK; cells], line: vec![NO_LINK; cells] },
            available: excluded.iter().map(|&e| !e).collect(),
        };
        for (p, faces) in wall_faces.iter().enumerate() {
            if walls.get(p) != Some(&true) {
                continue;
            }
            for &f in faces {
                let owner = face_at(mesh, f)?.owner as usize;
                if b.is_available(owner) {
                    b.walk(mesh, f, max_line_cells)?;
                }
            }
        }
        for c in 0..cells {
            if b.is_available(c) {
                b.push(c)?;
                b.close();
            }
        }
        Ok(b.lines)
    }

    pub fn count(&self) -> usize {
        self.ptr.len().saturating_sub(1)
    }

    fn span(&self, k: usize) -> Option<std::ops::Range<usize>> {
        Some(*self.ptr.get(k)?..*self.ptr.get(k.checked_add(1)?)?)
    }

    /// The cells of line `k` in order (empty when `k` is out of range).
    pub fn line(&self, k: usize) -> &[u32] {
        self.span(k).and_then(|r| self.cells.get(r)).unwrap_or(&[])
    }

    /// The faces between consecutive cells of line `k`: its length minus one.
    pub fn links(&self, k: usize) -> &[u32] {
        self.span(k).and_then(|r| self.links.get(r.start..r.end.saturating_sub(1))).unwrap_or(&[])
    }

    /// The line of `cell`, None when it is in no line.
    pub fn line_of(&self, cell: usize) -> Option<usize> {
        self.line.get(cell).copied().filter(|&l| l != NO_LINK).map(|l| l as usize)
    }

    /// The number of cells of the longest line (0 with no line).
    pub fn longest(&self) -> usize {
        (0..self.count()).filter_map(|k| self.span(k)).map(|r| r.len()).max().unwrap_or(0)
    }

    /// The links of `cell` in its line: the face to its predecessor and the face to its successor.
    pub(crate) fn links_of(&self, cell: usize) -> Result<[Option<u32>; 2]> {
        let (Some(&j), Some(&l)) = (self.slot.get(cell), self.line.get(cell)) else {
            return Err(Error::Internal(format!("cell {cell} is not in a line")));
        };
        let Some(span) = self.span(l as usize) else {
            return Err(Error::Internal(format!("line {l} of cell {cell} is missing")));
        };
        let j = j as usize;
        let before = if j > span.start { self.links.get(j - 1).copied() } else { None };
        let after = if j + 1 < span.end { self.links.get(j).copied() } else { None };
        Ok([before, after])
    }

    /// ρ with spectrum(T⁻¹A) ⊂ [1 − ρ, 1 + ρ] for the pressure matrix A with mass `mass[c]` (M_c > 0) on
    /// the cells in lines, and T its block-tridiagonal part (A's diagonal and the in-line links).
    ///
    /// Proof: T ⪰ diag(M_c + n_c), where n_c sums the coefficients of c's faces to other line cells that
    /// are not links (in-line differences and terms to cells outside the lines are ≥ 0 on T's diagonal).
    /// The off-diagonal part N of A has |xᵀNx| ≤ Σ_f a_f(x_P² + x_N²) = Σ_c n_c x_c² ≤ ρ Σ_c (M_c + n_c) x_c²
    /// ≤ ρ xᵀTx, so the eigenvalues of T⁻¹A = I + T⁻¹N lie in [1 − ρ, 1 + ρ].
    pub fn bound(&self, mesh: &Mesh, mass: &[f64]) -> Result<f64> {
        if mass.len() != mesh.cells() {
            return Err(Error::Invalid(format!("{} masses for {} cells", mass.len(), mesh.cells())));
        }
        let mut rho = 0.0f64;
        for &cell in &self.cells {
            let c = cell as usize;
            rho = rho.max(self.ratio(mesh, mass, c, self.links_of(c)?)?);
        }
        Ok(rho)
    }

    /// n_c/(M_c + n_c) of `cell` whose links in its line are `own`: n_c sums the couplings of its other faces to cells
    /// in lines.
    fn ratio(&self, mesh: &Mesh, mass: &[f64], cell: usize, own: [Option<u32>; 2]) -> Result<f64> {
        let m = mass.get(cell).copied().ok_or_else(|| Error::Internal(format!("cell {cell} has no mass")))?;
        if !(m.is_finite() && m > 0.0) {
            return Err(Error::Invalid(format!("cell {cell}: its mass {m} is not positive")));
        }
        for g in own.into_iter().flatten() {
            coupling(g as usize, face_at(mesh, g as usize)?.coeff)?;
        }
        let mut n = 0.0;
        for &f in mesh.faces_of(cell) {
            if own.contains(&Some(f)) {
                continue;
            }
            let face = face_at(mesh, f as usize)?;
            let Some(o) = face.other(cell) else { continue };
            if o == cell || self.line_of(o).is_none() {
                continue;
            }
            n += coupling(f as usize, face.coeff)?;
        }
        Ok(n / (m + n))
    }

    /// The same cells in the same order, with every link cut that the bound ρ of these lines does not need: a link is
    /// cut when both its cells keep n_c/(M_c + n_c) ≤ ρ with its coupling counted in n_c. Links are tried from each
    /// line's last to its first, so no kept link can be cut afterwards. The result's bound is ρ.
    pub fn trimmed(&self, mesh: &Mesh, mass: &[f64]) -> Result<Lines> {
        let rho = self.bound(mesh, mass)?;
        let missing = |j: usize| Error::Internal(format!("slot {j} is missing"));
        let kept = |links: &[u32], j: usize| links.get(j).copied().filter(|&g| g != NO_LINK);
        let mut links = self.links.clone();
        for k in 0..self.count() {
            let Some(span) = self.span(k) else { continue };
            // Slot j's link joins it to slot j + 1.
            for j in (span.start..span.end.saturating_sub(1)).rev() {
                let p = *self.cells.get(j).ok_or_else(|| missing(j))?;
                let q = *self.cells.get(j + 1).ok_or_else(|| missing(j + 1))?;
                let before = if j > span.start { kept(&links, j - 1) } else { None };
                let after = if j + 2 < span.end { kept(&links, j + 1) } else { None };
                if self.ratio(mesh, mass, p as usize, [before, None])? <= rho && self.ratio(mesh, mass, q as usize, [None, after])? <= rho {
                    *links.get_mut(j).ok_or_else(|| missing(j))? = NO_LINK;
                }
            }
        }
        let mut ptr = vec![0];
        let mut line = vec![NO_LINK; self.line.len()];
        for (j, &cell) in self.cells.iter().enumerate() {
            let slot = line.get_mut(cell as usize).ok_or_else(|| Error::Internal(format!("cell {cell} is missing")))?;
            *slot = id(ptr.len() - 1)?;
            if links.get(j) == Some(&NO_LINK) {
                ptr.push(j + 1);
            }
        }
        Ok(Lines { ptr, cells: self.cells.clone(), links, slot: self.slot.clone(), line })
    }
}

/// Chebyshev iterations on [1 − ρ, 1 + ρ] that reduce the error by `tau`: with κ = (1 + ρ)/(1 − ρ),
/// q = (√κ − 1)/(√κ + 1), k = ⌈ln(2/τ)/ln(1/q)⌉, since the error after k steps is at most 2q^k of the
/// initial (Saad §12.3.1). ρ = 0 (T = A) needs one step. `Error::Limit` above `max`.
pub fn chebyshev_iterations(rho: f64, tau: f64, max: usize) -> Result<usize> {
    if !(rho.is_finite() && (0.0..1.0).contains(&rho)) {
        return Err(Error::Invalid(format!("the line bound ρ = {rho} must lie in [0, 1)")));
    }
    if !(tau.is_finite() && tau > 0.0 && tau < 1.0) {
        return Err(Error::Invalid(format!("the tolerance {tau} must lie in (0, 1)")));
    }
    let k = if rho == 0.0 {
        1.0
    } else {
        let kappa = (1.0 + rho) / (1.0 - rho);
        let s = libm::sqrt(kappa);
        let q = (s - 1.0) / (s + 1.0);
        // ρ so small that κ rounds to 1 gives q = 0: one step, as for ρ = 0.
        libm::ceil(libm::log(2.0 / tau) / libm::log(1.0 / q)).max(1.0)
    };
    if k.is_nan() || k > max as f64 {
        return Err(Error::Limit(format!(
            "the pressure solve needs {k} Chebyshev iterations (line bound ρ = {rho:.4}), more than the limit of {max}: put the lines across the direction of the largest acoustic CFL, or take a smaller time step"
        )));
    }
    Ok(k as usize)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Limits;
    use crate::boundary::receivers;
    use crate::mesh::Periodic;
    use crate::testing::{PATCH_OF_FACE, box_block, box_mesh, jittered_box, mesh_of};
    use fieldcraft_mesh::block::{self, Block, Curve};
    use fieldcraft_model::ElementKind;
    use fieldcraft_solver::eigen::symmetric_eigen;
    use std::f64::consts::PI;

    /// Wall flags of the six test patches, `set` marking the walls.
    fn walls(set: &[usize]) -> [bool; 6] {
        let mut w = [false; 6];
        for &p in set {
            w[p] = true;
        }
        w
    }

    fn none(mesh: &Mesh) -> Vec<bool> {
        vec![false; mesh.cells()]
    }

    /// The owners of the faces on `patch`, in face order.
    fn owners_on(mesh: &Mesh, patch: u16) -> Vec<usize> {
        mesh.faces().iter().filter(|f| f.side == Side::Patch(patch)).map(|f| f.owner as usize).collect()
    }

    /// The line's cells are consecutive face neighbours, joined by the line's links.
    fn assert_walk(mesh: &Mesh, lines: &Lines, k: usize) {
        let cells = lines.line(k);
        for (j, (pair, &g)) in cells.windows(2).zip(lines.links(k)).enumerate() {
            let face = &mesh.faces()[g as usize];
            assert_eq!(face.other(pair[0] as usize), Some(pair[1] as usize), "line {k}: link {j} is not the face between its cells");
        }
    }

    #[test]
    fn a_wall_grows_one_line_per_wall_face() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [3, 4, 5], &[]);
        let lines = Lines::new(&mesh, &walls(&[0]), &none(&mesh), Limits::MAX_LINE_CELLS).expect("lines");
        assert_eq!(lines.count(), 12);
        let starts = owners_on(&mesh, 0);
        for k in 0..lines.count() {
            assert_eq!(lines.line(k).len(), 5);
            assert_eq!(lines.line(k)[0] as usize, starts[k]);
            let z: Vec<f64> = lines.line(k).iter().map(|&c| mesh.centres()[c as usize][2]).collect();
            assert!(z.windows(2).all(|w| w[0] < w[1]), "line {k} does not climb: {z:?}");
            assert_walk(&mesh, &lines, k);
        }
        for c in 0..mesh.cells() {
            assert!(lines.line_of(c).is_some());
        }
    }

    #[test]
    fn walls_at_both_ends_share_no_cell() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [3, 4, 5], &[]);
        let lines = Lines::new(&mesh, &walls(&[0, 1]), &none(&mesh), Limits::MAX_LINE_CELLS).expect("lines");
        assert_eq!(lines.count(), 12);
        assert!((0..lines.count()).all(|k| lines.line(k).len() == 5));
    }

    #[test]
    fn a_long_walk_is_split_at_the_cap() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [3, 4, 5], &[]);
        let lines = Lines::new(&mesh, &walls(&[0]), &none(&mesh), 2).expect("lines");
        assert_eq!(lines.count(), 36);
        let lengths: Vec<usize> = (0..lines.count()).map(|k| lines.line(k).len()).collect();
        assert_eq!(lengths, [2, 2, 1].repeat(12));
        assert_eq!(lines.longest(), 2);
    }

    #[test]
    fn lines_run_radially_through_an_o_grid() {
        let z = 0.1;
        let quarter = |k: u32| {
            let (s, c) = (PI / 2.0 * f64::from(k)).sin_cos();
            let rot = |p: [f64; 3]| [p[0] * c - p[1] * s, p[0] * s + p[1] * c, p[2]];
            let corners =
                [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, z], [2.0, 0.0, z], [0.0, 2.0, z], [0.0, 1.0, z]];
            Block {
                kind: ElementKind::Hex8,
                corners: corners.map(rot),
                divisions: [4, 8, 1],
                bias: [1.0; 3],
                curves: vec![
                    ([1, 2], Curve::Arc { center: [0.0; 3] }),
                    ([0, 3], Curve::Arc { center: [0.0; 3] }),
                    ([5, 6], Curve::Arc { center: [0.0, 0.0, z] }),
                    ([4, 7], Curve::Arc { center: [0.0, 0.0, z] }),
                ],
            }
        };
        let blocks: Vec<Block> = (0..4).map(quarter).collect();
        let bms: Vec<_> = blocks.iter().map(|b| block::block(b).expect("block")).collect();
        let mesh = Mesh::from_blocks(&bms, ElementKind::Hex8, &[PATCH_OF_FACE; 4], &[], &Limits::default()).expect("mesh");
        let lines = Lines::new(&mesh, &walls(&[5]), &none(&mesh), Limits::MAX_LINE_CELLS).expect("lines");
        assert_eq!(lines.count(), 32);
        for k in 0..lines.count() {
            assert_eq!(lines.line(k).len(), 4);
            let r: Vec<f64> = lines.line(k).iter().map(|&c| mesh.centres()[c as usize]).map(|p| p[0].hypot(p[1])).collect();
            assert!(r.windows(2).all(|w| w[0] < w[1]), "line {k} is not radial: {r:?}");
        }
    }

    /// A full annulus from radius `inner`: `layers` cells across, each as long as it is wide, `around` cells around;
    /// patch 5 is the inner wall.
    fn graded_annulus(inner: f64, layers: usize, around: usize) -> Mesh {
        let growth = (2.0 * PI / around as f64).exp();
        let outer = inner * growth.powi(layers as i32);
        let z = inner * 2.0 * PI / around as f64;
        let quarter = |k: u32| {
            let (s, c) = (PI / 2.0 * f64::from(k)).sin_cos();
            let rot = |p: [f64; 3]| [p[0] * c - p[1] * s, p[0] * s + p[1] * c, p[2]];
            let corners = [
                [inner, 0.0, 0.0],
                [outer, 0.0, 0.0],
                [0.0, outer, 0.0],
                [0.0, inner, 0.0],
                [inner, 0.0, z],
                [outer, 0.0, z],
                [0.0, outer, z],
                [0.0, inner, z],
            ];
            Block {
                kind: ElementKind::Hex8,
                corners: corners.map(rot),
                divisions: [layers, around / 4, 1],
                bias: [growth.powi(layers as i32 - 1), 1.0, 1.0],
                curves: vec![
                    ([1, 2], Curve::Arc { center: [0.0; 3] }),
                    ([0, 3], Curve::Arc { center: [0.0; 3] }),
                    ([5, 6], Curve::Arc { center: [0.0, 0.0, z] }),
                    ([4, 7], Curve::Arc { center: [0.0, 0.0, z] }),
                ],
            }
        };
        let blocks: Vec<Block> = (0..4).map(quarter).collect();
        let bms: Vec<_> = blocks.iter().map(|b| block::block(b).expect("block")).collect();
        Mesh::from_blocks(&bms, ElementKind::Hex8, &[PATCH_OF_FACE; 4], &[], &Limits::default()).expect("mesh")
    }

    /// On an annulus whose cells grow away from the wall, the trimmed lines keep the bound and the cells' order, keep only
    /// links the bound needs, and end near the wall.
    #[test]
    fn trimmed_lines_end_where_the_bound_no_longer_needs_them() {
        let (inner, layers, around) = (0.5, 16, 32);
        let mesh = graded_annulus(inner, layers, around);
        let full = Lines::new(&mesh, &walls(&[5]), &none(&mesh), Limits::MAX_LINE_CELLS).expect("lines");
        assert_eq!((full.count(), full.longest()), (around, layers));
        // c Δt is ten wall-cell widths: an acoustic Courant number of 10 across the lines at the wall.
        let c_dt = 10.0 * inner * 2.0 * PI / around as f64;
        let mass: Vec<f64> = mesh.volumes().iter().map(|v| 4.0 * v / (c_dt * c_dt)).collect();
        let rho = full.bound(&mesh, &mass).expect("bound");
        let trimmed = full.trimmed(&mesh, &mass).expect("trimmed");
        assert_eq!(trimmed.bound(&mesh, &mass).expect("bound"), rho);
        assert_eq!(trimmed.cells, full.cells);
        let over = |cell: usize, own: [Option<u32>; 2]| trimmed.ratio(&mesh, &mass, cell, own).expect("ratio") > rho;
        for k in 0..trimmed.count() {
            assert_walk(&mesh, &trimmed, k);
            for pair in trimmed.line(k).windows(2) {
                let (p, q) = (pair[0] as usize, pair[1] as usize);
                let [before, _] = trimmed.links_of(p).expect("links");
                let [_, after] = trimmed.links_of(q).expect("links");
                assert!(over(p, [before, None]) || over(q, [None, after]), "line {k}: the link from cell {p} to {q} could be cut");
            }
        }
        for k in 0..full.count() {
            let walk = full.line(k);
            let at_wall = trimmed.line_of(walk[0] as usize).expect("line");
            let far = trimmed.line_of(walk[layers - 1] as usize).expect("line");
            assert!(trimmed.line(at_wall).len() >= 2, "walk {k}: the wall cell lost its link");
            assert_eq!(trimmed.line(far).len(), 1, "walk {k}: the outermost cell is still in a line");
        }
        assert!(trimmed.longest() < layers / 2, "longest {}", trimmed.longest());
    }

    /// A line that is the whole matrix (ρ = 0) keeps every link.
    #[test]
    fn a_line_that_is_the_whole_matrix_is_not_cut() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [1, 1, 6], &[]);
        let lines = Lines::new(&mesh, &walls(&[0]), &none(&mesh), Limits::MAX_LINE_CELLS).expect("lines");
        let mass = vec![1.0; mesh.cells()];
        assert_eq!(lines.bound(&mesh, &mass).expect("bound"), 0.0);
        assert_eq!(lines.trimmed(&mesh, &mass).expect("trimmed"), lines);
    }

    #[test]
    fn wedge_lines_cross_the_triangles_only() {
        let mesh = box_mesh(ElementKind::Wedge6, [1.0, 1.0, 1.0], [2, 3, 4], &[]);
        let lines = Lines::new(&mesh, &walls(&[0]), &none(&mesh), Limits::MAX_LINE_CELLS).expect("lines");
        assert_eq!(lines.count(), 12);
        assert!((0..lines.count()).all(|k| lines.line(k).len() == 4));
        let quads = Lines::new(&mesh, &walls(&[2]), &none(&mesh), Limits::MAX_LINE_CELLS).expect("lines");
        assert_eq!(quads.count(), 48);
        assert_eq!(quads.longest(), 1);
    }

    #[test]
    fn receivers_are_in_no_line() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [3, 3, 6], &[]);
        let excluded = receivers(&mesh, &[1]).expect("receivers");
        let lines = Lines::new(&mesh, &walls(&[0]), &excluded, Limits::MAX_LINE_CELLS).expect("lines");
        assert_eq!(lines.count(), 9);
        assert!((0..lines.count()).all(|k| lines.line(k).len() == 4));
        for (c, &out) in excluded.iter().enumerate() {
            if out {
                assert_eq!(lines.line_of(c), None, "receiver cell {c} is in a line");
            }
        }
    }

    /// Dense A on the cells in lines (diagonal M_c and every face to another cell, out-of-line
    /// neighbours on the diagonal only) and T (A's diagonal and the in-line links), in line order.
    fn systems(mesh: &Mesh, lines: &Lines, dt: f64) -> (Vec<f64>, Vec<f64>, usize) {
        let cells: Vec<usize> = (0..lines.count()).flat_map(|k| lines.line(k).iter().map(|&c| c as usize)).collect();
        let n = cells.len();
        let mut pos = vec![None; mesh.cells()];
        for (i, &c) in cells.iter().enumerate() {
            pos[c] = Some(i);
        }
        let mut a = vec![0.0; n * n];
        for (i, &c) in cells.iter().enumerate() {
            a[i * n + i] = 4.0 * mesh.volumes()[c] / (dt * dt);
        }
        for face in mesh.faces() {
            let Side::Cell { cell, .. } = face.side else { continue };
            let (o, nb) = (face.owner as usize, cell as usize);
            if o == nb {
                continue;
            }
            match (pos[o], pos[nb]) {
                (Some(i), Some(j)) => {
                    a[i * n + i] += face.coeff;
                    a[j * n + j] += face.coeff;
                    a[i * n + j] -= face.coeff;
                    a[j * n + i] -= face.coeff;
                }
                (Some(i), None) => a[i * n + i] += face.coeff,
                (None, Some(j)) => a[j * n + j] += face.coeff,
                (None, None) => {}
            }
        }
        let mut t = vec![0.0; n * n];
        for i in 0..n {
            t[i * n + i] = a[i * n + i];
        }
        for k in 0..lines.count() {
            for (pair, &g) in lines.line(k).windows(2).zip(lines.links(k)) {
                let i = pos[pair[0] as usize].expect("line cell");
                let j = pos[pair[1] as usize].expect("line cell");
                let coeff = mesh.faces()[g as usize].coeff;
                t[i * n + j] = -coeff;
                t[j * n + i] = -coeff;
            }
        }
        (a, t, n)
    }

    /// The lower Cholesky factor L of a dense SPD matrix (row-major, n × n), T = L Lᵀ.
    fn cholesky(t: &[f64], n: usize) -> Vec<f64> {
        let mut l = vec![0.0; n * n];
        for j in 0..n {
            let d = t[j * n + j] - (0..j).map(|k| l[j * n + k] * l[j * n + k]).sum::<f64>();
            assert!(d > 0.0, "T is not positive definite at {j}");
            l[j * n + j] = d.sqrt();
            for i in j + 1..n {
                let s = t[i * n + j] - (0..j).map(|k| l[i * n + k] * l[j * n + k]).sum::<f64>();
                l[i * n + j] = s / l[j * n + j];
            }
        }
        l
    }

    /// Solves L x = b by forward substitution.
    fn forward(l: &[f64], n: usize, b: &[f64]) -> Vec<f64> {
        let mut x = vec![0.0; n];
        for i in 0..n {
            x[i] = (b[i] - (0..i).map(|k| l[i * n + k] * x[k]).sum::<f64>()) / l[i * n + i];
        }
        x
    }

    /// C = L⁻¹ A L⁻ᵀ, which has the eigenvalues of T⁻¹A.
    fn whitened(a: &[f64], t: &[f64], n: usize) -> Vec<f64> {
        let l = cholesky(t, n);
        // Columns of Y = L⁻¹ A; C = L⁻¹ Yᵀ, where Yᵀ's column j is row j of Y.
        let y_cols: Vec<Vec<f64>> = (0..n).map(|j| forward(&l, n, &(0..n).map(|i| a[i * n + j]).collect::<Vec<_>>())).collect();
        let mut c = vec![0.0; n * n];
        for j in 0..n {
            let col = forward(&l, n, &(0..n).map(|i| y_cols[i][j]).collect::<Vec<_>>());
            for i in 0..n {
                c[i * n + j] = col[i];
            }
        }
        c
    }

    fn check_bound(name: &str, mesh: &Mesh, walls: &[bool], excluded: &[bool], dt: f64, cap: usize) {
        let lines = Lines::new(mesh, walls, excluded, cap).expect("lines");
        let mass: Vec<f64> = mesh.volumes().iter().map(|v| 4.0 * v / (dt * dt)).collect();
        let rho = lines.bound(mesh, &mass).expect("bound");
        assert!(rho < 1.0, "{name}: rho {rho}");
        let spectrum = |lines: &Lines| {
            let (a, t, n) = systems(mesh, lines, dt);
            let c = whitened(&a, &t, n);
            let (lambda, _) = symmetric_eigen(&c, n).expect("eigen");
            // The computed eigenvalues are those of C + E with ‖E‖₂ of order n·ε·‖C‖₂ (Golub & Van Loan, Matrix
            // Computations, 4th ed. 2013, §8.3: symmetric QR and its reduction are backward stable), and by Weyl's
            // inequality each moves by at most ‖E‖₂; ‖C‖_F ≥ ‖C‖₂.
            let tol = n as f64 * f64::EPSILON * c.iter().map(|x| x * x).sum::<f64>().sqrt();
            for &l in &lambda {
                assert!(l >= 1.0 - rho - tol && l <= 1.0 + rho + tol, "{name}: eigenvalue {l} outside 1 ± {rho} (± {tol:e})");
            }
            lambda
        };
        let lambda = spectrum(&lines);
        let trimmed = lines.trimmed(mesh, &mass).expect("trimmed");
        assert_eq!(trimmed.bound(mesh, &mass).expect("bound"), rho, "{name}: the trimmed bound");
        spectrum(&trimmed);
        let worst = lambda.iter().map(|l| (l - 1.0).abs()).fold(0.0, f64::max);
        let kappa = (1.0 + rho) / (1.0 - rho);
        eprintln!(
            "{name}: rho {rho:.6} max|lambda-1|/rho {:.6} kappa {kappa:.6} k {:?}",
            worst / rho,
            chebyshev_iterations(rho, 2f64.powi(-53), Limits::MAX_SOLVE_ITERATIONS)
        );
    }

    #[test]
    fn the_bound_holds_the_spectrum() {
        let mut thin_block = box_block(ElementKind::Hex8, [1.0, 1.0, 0.2], [4, 4, 8]);
        thin_block.bias = [1.0, 1.0, 8.0];
        let periodic = [Periodic { a: 5, b: 3, shift: [1.0, 0.0, 0.0] }, Periodic { a: 2, b: 4, shift: [0.0, 1.0, 0.0] }];
        let thin = mesh_of(&thin_block, &periodic);
        let no_receivers = none(&thin);
        check_bound("thin cells, CFL 1", &thin, &walls(&[0, 1]), &no_receivers, 0.25, Limits::MAX_LINE_CELLS);
        check_bound("thin cells, CFL 4", &thin, &walls(&[0, 1]), &no_receivers, 1.0, Limits::MAX_LINE_CELLS);
        // Columns of 8 split into 3, 3 and 2: the cuts are couplings between lines, which the bound counts.
        check_bound("thin cells, split lines", &thin, &walls(&[0]), &no_receivers, 0.25, 3);
        let jittered = jittered_box(ElementKind::Hex8, [1.0, 1.0, 1.0], [4, 4, 4], 0.2);
        check_bound("jittered hex", &jittered, &walls(&[0]), &none(&jittered), 0.25, Limits::MAX_LINE_CELLS);
        let wedges = box_mesh(ElementKind::Wedge6, [1.0, 1.0, 1.0], [3, 3, 4], &[]);
        check_bound("wedges", &wedges, &walls(&[0]), &none(&wedges), 0.25, Limits::MAX_LINE_CELLS);
        let box_rx = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [3, 3, 6], &[]);
        let excluded = receivers(&box_rx, &[1]).expect("receivers");
        check_bound("receivers excluded", &box_rx, &walls(&[0]), &excluded, 0.25, Limits::MAX_LINE_CELLS);
    }

    #[test]
    fn chebyshev_count() {
        assert_eq!(chebyshev_iterations(0.0, 0.5, 10).expect("count"), 1);
        assert_eq!(chebyshev_iterations(0.25, 2f64.powi(-24), 100).expect("count"), 9);
        let taus = [1e-2, 1e-4, 1e-8, 1e-16];
        let counts: Vec<usize> = taus.iter().map(|&t| chebyshev_iterations(0.5, t, Limits::MAX_SOLVE_ITERATIONS).expect("count")).collect();
        assert!(counts.windows(2).all(|w| w[0] <= w[1]), "{counts:?}");
        for rho in [1.0, -0.1, f64::NAN] {
            assert!(matches!(chebyshev_iterations(rho, 0.5, 10), Err(Error::Invalid(_))), "rho {rho}");
        }
        for tau in [0.0, 1.0, f64::NAN] {
            assert!(matches!(chebyshev_iterations(0.25, tau, 10), Err(Error::Invalid(_))), "tau {tau}");
        }
        assert!(matches!(chebyshev_iterations(0.25, 2f64.powi(-24), 8), Err(Error::Limit(_))));
    }

    #[test]
    fn refusals() {
        let mesh = box_mesh(ElementKind::Hex8, [1.0, 1.0, 1.0], [3, 4, 5], &[]);
        assert!(Lines::new(&mesh, &[false; 5], &none(&mesh), Limits::MAX_LINE_CELLS).is_err());
        assert!(Lines::new(&mesh, &walls(&[0]), &vec![false; mesh.cells() - 1], Limits::MAX_LINE_CELLS).is_err());
        assert!(Lines::new(&mesh, &walls(&[0]), &none(&mesh), 0).is_err());
        let lines = Lines::new(&mesh, &walls(&[0]), &none(&mesh), Limits::MAX_LINE_CELLS).expect("lines");
        let first = lines.line(0)[0] as usize;
        for bad in [0.0, f64::NAN] {
            let mut mass = vec![1.0; mesh.cells()];
            mass[first] = bad;
            assert!(lines.bound(&mesh, &mass).is_err(), "mass {bad}");
            assert!(lines.trimmed(&mesh, &mass).is_err(), "mass {bad}");
        }
        assert!(matches!(coupling(3, 0.0), Err(Error::Invalid(_))));
        assert!(matches!(coupling(3, f64::NAN), Err(Error::Invalid(_))));
    }
}
