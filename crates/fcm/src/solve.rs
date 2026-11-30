//! The linear static step on the grid: from a face-tagged surface, a material, supports and
//! loads to the displacement and stress anywhere in the part.

use std::collections::BTreeMap;

use fieldcraft_fem::{DofLayout, DofSet};
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_solver::Limits;
use fieldcraft_solver::cholesky::{Factor, FactorError, PIVOT_TOLERANCE, UpperColumns};
use fieldcraft_solver::ordering::element_dissection;
use fieldcraft_solver::sparse::{NodeGraph, add_block};

use crate::cell::{self, Face, Lame, Shapes, Surface};
use crate::dense::Estimate;
use crate::exact;
use crate::gauss::gauss_legendre;
use crate::grid::{self, Grid, MAX_DEPTH, QuadPoint, cross, dot, sub};
use crate::inside::Solid;
use crate::legendre::MAX_DEGREE;
use crate::moments::{Moments, Scratch};
use crate::space::{Kind, NONE, Space, local_modes};
use crate::{Error, Result};

/// Cells of the grid, at most (most of them outside the part).
const MAX_CELLS: usize = 4_000_000;
/// Entries of the sparse stiffness, at most (8 bytes each for the values and the column
/// indices: 2.9 GB).
const MAX_MATRIX_ENTRIES: usize = 180_000_000;
/// Quadrature points of one cut cell left to the octree, at most: its points grow eightfold with
/// every level. A cell integrated from its triangles (`exact.rs`) is not counted against this:
/// it takes a fixed number of points for each triangle that touches it, so its work is bounded
/// by the surface, as sorting the surface into the cells is.
const MAX_CELL_POINTS: usize = 4_000_000;
/// Bytes of cell matrices in memory together: the cells are integrated in blocks of as many as
/// fit (a cell's stiffness and its three support matrices), at least one and at most
/// [`MOST_BLOCK`]. The block depends on the degree only, never on the threads, and the cells
/// are assembled in order whatever it is.
const BLOCK_BYTES: usize = 1 << 30;
const MOST_BLOCK: usize = 256;
/// Cells classified per parallel task.
const GRAIN: usize = 4096;
/// A point this close to a grid plane, as a fraction of the cell size, may be evaluated in the
/// cell on either side.
const NEAR: f64 = 1e-6; // unit-factors: relative to the cell size

/// A linear elastic, isotropic material, in SI units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Material {
    pub young: f64,
    pub poisson: f64,
    /// Mass per volume, for gravity.
    pub density: f64,
}

impl Material {
    fn lame(&self) -> Result<Lame> {
        let (e, nu) = (self.young, self.poisson);
        if !(e > 0.0 && e.is_finite() && nu > -1.0 && nu < 0.5) {
            return Err(Error::Invalid(format!("isotropic constants E = {e}, ν = {nu} are not a stable material")));
        }
        if !(self.density >= 0.0 && self.density.is_finite()) {
            return Err(Error::Invalid(format!("density {} is not a mass per volume", self.density)));
        }
        Ok(Lame { lambda: e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)), mu: e / (2.0 * (1.0 + nu)) })
    }
}

/// The material of the cell volume outside the part: the material itself with the fraction of
/// its stiffness.
fn fictitious_material(lame: &Lame, fraction: f64) -> Lame {
    Lame { lambda: fraction * lame.lambda, mu: fraction * lame.mu }
}

/// The fraction of the fictitious stiffness at which the shear stiffness of the fictitious volume
/// keeps the margin of [`Options::FICTITIOUS`] over the pivot tolerance for this material
/// ([`Options::fictitious`]): `FICTITIOUS · (λ + 2μ) / 2μ`.
fn margin_fraction(lame: &Lame) -> f64 {
    Options::FICTITIOUS * (lame.lambda + 2.0 * lame.mu).max(2.0 * lame.mu) / (2.0 * lame.mu)
}

/// Prescribed displacement components of a face, in the global axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Support {
    /// The face tag of the surface's triangles.
    pub face: u32,
    /// The components that are prescribed; the others are free.
    pub fixed: [bool; 3],
    /// The prescribed values (those of free components are ignored).
    pub value: [f64; 3],
}

/// A load, in SI units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Load {
    /// A pressure on a face, pushing into the part.
    Pressure { face: u32, pressure: f64 },
    /// A force per area on a face, in the global axes.
    Traction { face: u32, traction: [f64; 3] },
    /// A total force on a face, spread evenly over its area.
    Force { face: u32, force: [f64; 3] },
    /// A uniform acceleration of the whole part (it loads the part with density × acceleration).
    Gravity { acceleration: [f64; 3] },
}

/// The shape functions every cell carries ([`Options::basis`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Basis {
    /// The full tensor product of the one-dimensional functions of degree p: (p + 1)³ modes a
    /// cell.
    #[default]
    Tensor,
    /// The trunk space of Szabó and Babuška: the modes of the tensor product whose degrees sum
    /// to at most p (the two linear functions of an axis not counted). It holds every polynomial
    /// of total degree p with far fewer modes: 8 + 12 (p − 1) a cell up to degree 3, plus
    /// 3 (p − 2)(p − 3) from degree 4 and (p − 3)(p − 4)(p − 5)/6 from degree 6 on (74 instead
    /// of 216 at degree 5). Degree for degree it is less accurate than the tensor product: on
    /// Lamé's cylinder it reaches the accuracy of the tensor product of degree 4 at degree 6,
    /// with fewer unknowns (`tests/lame.rs`). It saves memory.
    Trunk,
}

/// How the part is discretised.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Options {
    /// The size of the grid's cubic cells.
    pub cell_size: f64,
    /// The polynomial degree of the shape functions, 1..=[`MAX_DEGREE`].
    pub degree: usize,
    /// The depth of the octree under a cut cell where the surface in it is curved,
    /// 0..=[`MAX_DEPTH`].
    pub depth: usize,
    /// The stiffness of the cell volume outside the part, as a fraction of the material's.
    ///
    /// **Nearly incompressible materials.** The factorization measures a pivot against the
    /// diagonal entry of its equation, which the material's longitudinal stiffness λ + 2μ sets,
    /// while the smallest pivot of an unknown that lives in the fictitious volume is set by the
    /// fraction of the shear stiffness 2μ. As Poisson's ratio approaches one half their ratio
    /// (λ + 2μ) / 2μ = (1 − ν) / (1 − 2ν) grows without bound (2500 at ν = 0.4999), and a
    /// fraction that is safe for steel leaves the system singular to working precision. When
    /// that happens the step is solved again with a hundred times the fraction, at most up to
    /// `FICTITIOUS · (λ + 2μ) / 2μ`, where the fictitious shear stiffness has the margin over the
    /// pivot tolerance that [`Options::FICTITIOUS`] gives a compressible material; a part that
    /// is not held stays singular at any fraction. [`Stats::fictitious`] is the fraction the
    /// solution was computed with. A larger fraction costs accuracy where a cell holds little
    /// material, and the pressure of a nearly incompressible material shows it first: for a
    /// block of ν = 0.4999 in tension whose worst cell holds 1.5 % material, the largest stress
    /// error is 0.3 % of the stress at the fraction 1e-8 and 8 % at 2.5e-5 (`tests/patch.rs`).
    pub fictitious: f64,
    /// Where the grid starts: this many cells before the lowest corner of the part's bounding
    /// box, each component in `[0, 1)`.
    pub offset: [f64; 3],
    /// The shape functions of a cell.
    pub basis: Basis,
}

impl Options {
    /// The default degree, a starting point and no constant of the method: degree 2 stiffens as
    /// Poisson's ratio approaches one half (MacNeal–Harder's thick cylinder is 5 to 8.5 % short
    /// there and within 0.3 % from degree 3 on, `tests/benchmarks.rs`), and every degree more
    /// adds to the modes of a cell (27, 64 and 125 at degrees 2, 3 and 4).
    pub const DEGREE: usize = 3;
    /// The octree serves only the cut cells that are not integrated from their triangles
    /// ([`Stats::exact_cells`] counts those that are), and of them only where the surface is
    /// curved: flat faces are integrated without it, exactly unless so many edges cross a leaf
    /// that split points are merged ([`crate::grid`]). Where the surface is curved, the depth
    /// sets the accuracy of the cell's matrices. Measured on a prism of 48 sides in one cell,
    /// against its closed-form volume and second moment (the tests of `exact.rs`), the octree
    /// is off by 2e-4 of them at depth 2, by 3e-5 at depth 3, by 2e-5 at depth 4 and by 5e-6 at
    /// depth 5, and each level about doubles the points of such a cell. The default keeps a
    /// cell left to the octree within 1e-4 of its moments; [`Options::depth`] sets another.
    pub const DEPTH: usize = 3;
    /// The stiffness of a cut cell's volume outside the part keeps the unknowns of a cell that
    /// holds little material from being undetermined. The error it adds is of its own order, so
    /// it is as small as the factorization allows: two decades above the pivot the sparse
    /// Cholesky still accepts ([`PIVOT_TOLERANCE`]).
    pub const FICTITIOUS: f64 = 100.0 * PIVOT_TOLERANCE;

    /// The defaults with this cell size.
    pub fn new(cell_size: f64) -> Options {
        Options { cell_size, degree: Options::DEGREE, depth: Options::DEPTH, fictitious: Options::FICTITIOUS, offset: [0.0; 3], basis: Basis::Tensor }
    }

    fn check(&self) -> Result<()> {
        if !(1..=MAX_DEGREE).contains(&self.degree) {
            return Err(Error::Invalid(format!("degree {} is not in 1..={MAX_DEGREE}", self.degree)));
        }
        if self.depth > MAX_DEPTH {
            return Err(Error::Invalid(format!("octree depth {} is above {MAX_DEPTH}", self.depth)));
        }
        if !(self.fictitious > 0.0 && self.fictitious <= 1.0) {
            return Err(Error::Invalid(format!("fictitious stiffness {} is not in (0, 1]", self.fictitious)));
        }
        Ok(())
    }
}

/// The force the supports of a face exert on the part.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Reaction {
    pub face: u32,
    pub force: [f64; 3],
}

/// What a solution was computed with.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stats {
    /// Cells of the grid along each axis.
    pub cells: [usize; 3],
    /// Cells wholly inside the part.
    pub inside_cells: usize,
    /// Cells the surface cuts.
    pub cut_cells: usize,
    /// Unknowns of the system.
    pub unknowns: usize,
    /// Cut cells integrated from their triangles (`exact.rs`); the others are in a position
    /// that leaves them to the quadrature of [`crate::grid`].
    pub exact_cells: usize,
    /// Of the cut cells left to that quadrature, those whose octree stopped at its depth
    /// ([`Options::depth`]) where the surface is still curved: their matrices are approximate,
    /// to what the depth resolves ([`Options::DEPTH`] has measured figures). The count is of
    /// that limit alone: a cell of flat faces left to the quadrature is integrated exactly
    /// unless so many edges cross one of its leaves that split points are merged (`grid.rs`),
    /// and such a cell is not counted.
    pub depth_limited_cells: usize,
    /// Quadrature points of the cut cells.
    pub quadrature_points: usize,
    /// Entries of the Cholesky factor.
    pub factor_entries: usize,
    /// The volume of the part as the cells hold it.
    pub volume: f64,
    /// The volume the surface encloses: the difference to `volume` is the error of the cells'
    /// integration.
    pub surface_volume: f64,
    /// The smallest fraction of a cut cell that holds material (the conditioning of the system
    /// degrades as it falls).
    pub smallest_fraction: f64,
    /// The largest Nitsche parameter of a supported cell, a stiffness per area.
    pub largest_nitsche: f64,
    /// Supported cells whose Nitsche parameter comes from an eigenvalue iteration that used its
    /// steps up before it settled (`dense.rs`): the parameter is then a little smaller than
    /// twice the eigenvalue, by about a hundredth of it as a rule, and it is shown to exceed the
    /// eigenvalue, as every parameter is.
    pub unsettled_parameters: usize,
    /// Supported cells whose eigenvalue iteration stopped below half the eigenvalue (its start
    /// held next to nothing of the largest eigenvector), so that the parameter is twice an
    /// upper bound of the eigenvalue instead (`dense.rs`). Such a parameter can be well above
    /// what is needed, which costs accuracy at that support and never stability.
    pub bounded_parameters: usize,
    /// The fictitious stiffness the solution was computed with: [`Options::fictitious`], or a
    /// larger fraction when the system was singular to working precision at that one.
    pub fictitious: f64,
}

/// How far two solutions of the same step are apart ([`Solution::change_from`]): an indicator
/// of convergence, not a bound of the error.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Change {
    /// The change of the strain energy, (U − U_coarser) / U.
    pub strain_energy: f64,
    /// The change of the largest von Mises stress over the points, (peak − peak_coarser) / peak.
    pub peak_von_mises: f64,
    /// The largest difference of the von Mises stress at any one of the points, as a fraction of
    /// the peak.
    pub von_mises: f64,
    /// The points both solutions have a stress at.
    pub points: usize,
}

/// A solved step.
#[derive(Debug, Clone)]
pub struct Solution {
    grid: Grid,
    shapes: Shapes,
    lame: Lame,
    slot: Vec<u32>,
    cell_modes: Vec<usize>,
    /// Three displacement coefficients per mode.
    u: Vec<f64>,
    pub stats: Stats,
    /// The strain energy of the part, ½ ∫ σ : ε dV.
    pub strain_energy: f64,
    /// The reaction of every supported face, by face tag.
    pub reactions: Vec<Reaction>,
}

impl Solution {
    /// The active cell that holds `x` and its natural coordinates there.
    fn locate(&self, x: [f64; 3]) -> Option<(usize, [f64; 3])> {
        let h = self.grid.spacing;
        let candidates = [0, 1, 2].map(|a| self.grid.holding(a, x[a], NEAR));
        for k in candidates[2].into_iter().flatten() {
            for j in candidates[1].into_iter().flatten() {
                for i in candidates[0].into_iter().flatten() {
                    let Some(&slot) = self.slot.get(self.grid.index([i, j, k])) else { continue };
                    if slot != NONE {
                        // From the cell's own corner, as its surface pieces and its quadrature are.
                        let lo = self.grid.lo([i, j, k]);
                        return Some((slot as usize, [0, 1, 2].map(|a| 2.0 * (x[a] - lo[a]) / h - 1.0)));
                    }
                }
            }
        }
        None
    }

    /// The displacement and its gradient ∂uᵢ/∂xⱼ at `x`.
    fn field(&self, x: [f64; 3]) -> Option<([f64; 3], [[f64; 3]; 3])> {
        let (slot, xi) = self.locate(x)?;
        let modes = self.shapes.len();
        let cell = self.cell_modes.get(slot * modes..(slot + 1) * modes)?;
        let local = local_unknowns(cell, &self.u);
        Some(cell::field(&self.shapes, xi, self.grid.spacing, &local))
    }

    /// The displacement at a point of the part; `None` outside the cells that hold material. In
    /// the part of a cut cell outside the material it is the cell's polynomial continued.
    pub fn displacement(&self, x: [f64; 3]) -> Option<[f64; 3]> {
        self.field(x).map(|(u, _)| u)
    }

    /// The stress at a point of the part, in the order xx, yy, zz, xy, xz, yz.
    pub fn stress(&self, x: [f64; 3]) -> Option<[f64; 6]> {
        let (_, g) = self.field(x)?;
        let (lambda, mu) = (self.lame.lambda, self.lame.mu);
        let dilatation = lambda * (g[0][0] + g[1][1] + g[2][2]);
        Some([
            dilatation + 2.0 * mu * g[0][0],
            dilatation + 2.0 * mu * g[1][1],
            dilatation + 2.0 * mu * g[2][2],
            mu * (g[0][1] + g[1][0]),
            mu * (g[0][2] + g[2][0]),
            mu * (g[1][2] + g[2][1]),
        ])
    }

    /// The von Mises stress at a point of the part.
    pub fn von_mises(&self, x: [f64; 3]) -> Option<f64> {
        self.stress(x).map(|s| fieldcraft_fem::von_mises(&s))
    }

    /// How far this solution is from a coarser one of the same step (the same part, material,
    /// supports and loads; usually one degree lower on the same grid): the relative change of
    /// the strain energy and of the von Mises stress at `points` (the points of interest, for
    /// example the vertices of the part's surface).
    ///
    /// This is the p-extension's own check (B. Szabó, I. Babuška, *Finite Element Analysis*,
    /// Wiley 1991: a sequence of solutions of rising degree on one mesh). For Galerkin solutions
    /// in nested spaces under prescribed loads the energy of their difference is twice the
    /// difference of their strain energies, so the square root of [`Change::strain_energy`] is
    /// the distance between the two solutions in the energy norm, relative to the solution.
    /// Here that holds approximately (the supports are imposed weakly and the cells' volume
    /// outside the part has a small stiffness). The numbers tell how much the last refinement
    /// still moved the result. They are an indicator, not a bound: a small change is necessary
    /// for a converged result and does not prove one, and a stress at a sharp re-entrant edge
    /// never settles. A ratio whose denominator is zero is zero when nothing changed and
    /// infinite otherwise.
    pub fn change_from(&self, coarser: &Solution, points: &[[f64; 3]]) -> Change {
        let ratio = |change: f64, of: f64| {
            if of != 0.0 {
                change / of
            } else if change == 0.0 {
                0.0
            } else {
                f64::INFINITY
            }
        };
        let (mut peak, mut peak_coarser, mut apart, mut count) = (0.0f64, 0.0f64, 0.0f64, 0usize);
        for x in points {
            let (Some(fine), Some(coarse)) = (self.von_mises(*x), coarser.von_mises(*x)) else { continue };
            if !(fine.is_finite() && coarse.is_finite()) {
                continue;
            }
            peak = peak.max(fine);
            peak_coarser = peak_coarser.max(coarse);
            apart = apart.max((fine - coarse).abs());
            count += 1;
        }
        Change {
            strain_energy: ratio(self.strain_energy - coarser.strain_energy, self.strain_energy),
            peak_von_mises: ratio(peak - peak_coarser, peak),
            von_mises: ratio(apart, peak),
            points: count,
        }
    }
}

/// The unknowns of a cell's modes, three per mode.
fn local_unknowns(cell: &[usize], u: &[f64]) -> Vec<f64> {
    cell.iter().flat_map(|mode| (0..3).map(move |i| u.get(3 * mode + i).copied().unwrap_or(0.0))).collect()
}

/// What each face carries, and the body force per volume.
fn conditions(supports: &[Support], loads: &[Load], areas: &BTreeMap<u32, f64>, density: f64) -> Result<(BTreeMap<u32, Face>, [f64; 3])> {
    let area = |face: u32| areas.get(&face).copied().filter(|a| *a > 0.0).ok_or_else(|| Error::Invalid(format!("the surface has no face {face}")));
    let finite = |what: &str, values: &[f64]| {
        if values.iter().all(|x| x.is_finite()) { Ok(()) } else { Err(Error::Invalid(format!("{what} is not finite"))) }
    };
    let mut faces: BTreeMap<u32, Face> = BTreeMap::new();
    let mut body = [0.0; 3];
    for support in supports {
        area(support.face)?;
        if !support.fixed.iter().any(|f| *f) {
            return Err(Error::Invalid(format!("the support of face {} fixes no component", support.face)));
        }
        let face = faces.entry(support.face).or_default();
        for i in 0..3 {
            if !support.fixed[i] {
                continue;
            }
            if face.fixed[i] {
                return Err(Error::Invalid(format!("component {} of face {} is prescribed twice", i + 1, support.face)));
            }
            // The value of a free component is not read ([`Support::value`]).
            finite("a prescribed displacement", &[support.value[i]])?;
            face.fixed[i] = true;
            face.value[i] = support.value[i];
        }
    }
    for load in loads {
        match *load {
            Load::Pressure { face, pressure } => {
                area(face)?;
                finite("a pressure", &[pressure])?;
                faces.entry(face).or_default().pressure += pressure;
            }
            Load::Traction { face, traction } => {
                area(face)?;
                finite("a traction", &traction)?;
                let entry = faces.entry(face).or_default();
                for i in 0..3 {
                    entry.traction[i] += traction[i];
                }
            }
            Load::Force { face, force } => {
                let area = area(face)?;
                finite("a force", &force)?;
                let entry = faces.entry(face).or_default();
                for i in 0..3 {
                    entry.traction[i] += force[i] / area;
                }
            }
            Load::Gravity { acceleration } => {
                finite("an acceleration", &acceleration)?;
                for i in 0..3 {
                    body[i] += density * acceleration[i];
                }
            }
        }
    }
    if !faces.values().any(Face::supported) {
        return Err(Error::Invalid("the part has no support: prescribe the displacement of at least one face".into()));
    }
    Ok((faces, body))
}

fn factor_error(e: FactorError) -> Error {
    match e {
        FactorError::NotPositiveDefinite { column } | FactorError::Singular { column } => Error::Singular(format!(
            "the stiffness is singular to working precision (equation {column}): the supports leave a rigid motion of the part free, or a cell holds so little material that the fictitious stiffness no longer determines its unknowns"
        )),
        FactorError::TooLarge { entries, limit } => {
            Error::Limit(format!("the factorization needs {entries} entries; the limit is {limit} (use a larger cell size or a lower degree)"))
        }
        FactorError::OutOfMemory { entries } => Error::Limit(format!("no memory for a factorization of {entries} entries")),
        FactorError::Internal(message) => Error::Internal(message),
        FactorError::Cancelled => Error::Invalid("cancelled".into()),
    }
}

/// What a cut cell contributes.
struct CutCell {
    stiffness: Vec<f64>,
    /// The moments of the part in the cell: its stiffness alone, with no fictitious stiffness
    /// and no support terms, is computed from them again for the strain energy.
    inside: Moments,
    load: Vec<f64>,
    nitsche: f64,
    /// What the eigenvalue of the parameter is ([`Stats::unsettled_parameters`],
    /// [`Stats::bounded_parameters`]).
    estimate: Estimate,
    volume: f64,
    points: usize,
    /// Whether it was integrated from its triangles.
    exact: bool,
    /// Whether its octree stopped where the surface is curved ([`Stats::depth_limited_cells`]).
    depth_limited: bool,
}

/// Solve one linear static step of the part bounded by `surface` (closed, outward-oriented, in
/// SI units, its triangles tagged with their faces).
///
/// Fails with [`Error::Invalid`] on unusable input, [`Error::Limit`] when the grid, the system or
/// its factorization would be too large, and [`Error::Singular`] when the supports do not hold
/// the part.
pub fn solve(
    surface: &BoundarySurface,
    material: &Material,
    supports: &[Support],
    loads: &[Load],
    options: &Options,
    limits: &Limits,
) -> Result<Solution> {
    let lame = material.lame()?;
    options.check()?;
    // The fictitious stiffness is as small as the factorization allows ([`Options::fictitious`]):
    // the fraction asked for, then a hundred times more at a time, and no less than the default,
    // up to the one that keeps the margin for this material. Each step multiplies the fraction
    // and the default is at most four steps from the largest, so the loop ends after at most
    // six solves.
    let most = margin_fraction(&lame).min(1.0);
    let mut fictitious = options.fictitious;
    loop {
        match solve_at(surface, material, &lame, supports, loads, options, limits, fictitious) {
            Err(Error::Singular(_)) if fictitious < most => fictitious = (fictitious * FICTITIOUS_STEP).max(Options::FICTITIOUS).min(most),
            result => return result,
        }
    }
}

/// How much the fictitious stiffness is raised at a time when the system is singular to working
/// precision: the two decades of margin [`Options::FICTITIOUS`] has over the pivot tolerance.
const FICTITIOUS_STEP: f64 = 100.0;

/// [`solve`] with the fictitious stiffness `fictitious` in place of the options', for options
/// that are checked and the material's Lamé constants `lame`.
#[allow(clippy::too_many_arguments)]
fn solve_at(
    surface: &BoundarySurface,
    material: &Material,
    lame: &Lame,
    supports: &[Support],
    loads: &[Load],
    options: &Options,
    limits: &Limits,
    fictitious: f64,
) -> Result<Solution> {
    let lame = *lame;
    let p = options.degree;
    let shapes =
        Shapes::new(p, local_modes(p, options.basis == Basis::Trunk)).ok_or_else(|| Error::Internal("the cell's modes lack a vertex mode".into()))?;
    let m = shapes.len();
    let n = 3 * m;
    let block_size = (BLOCK_BYTES / (4 * 8 * n * n)).clamp(1, MOST_BLOCK);

    // The surface on the grid.
    let vertices = surface.points();
    if surface.triangles().is_empty() {
        return Err(Error::Invalid("the surface has no triangles".into()));
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in vertices {
        for a in 0..3 {
            lo[a] = lo[a].min(v[a]);
            hi[a] = hi[a].max(v[a]);
        }
    }
    let grid = Grid::over(lo, hi, options.cell_size, options.offset, MAX_CELLS)?;
    let h = grid.spacing;
    let mut triangles = Vec::with_capacity(surface.triangles().len());
    for t in surface.triangles() {
        let corner = |v: u32| {
            vertices.get(v as usize).map(|x| grid.snap(*x)).ok_or_else(|| Error::Internal("a surface triangle names a missing vertex".into()))
        };
        triangles.push([corner(t[0])?, corner(t[1])?, corner(t[2])?]);
    }
    let tags: Vec<u32> = (0..triangles.len()).map(|t| surface.tri_face().get(t).copied().unwrap_or(0)).collect();
    let mut normals = Vec::with_capacity(triangles.len());
    let mut areas: BTreeMap<u32, f64> = BTreeMap::new();
    for (t, tag) in triangles.iter().zip(&tags) {
        let normal = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let length = dot(normal, normal).sqrt();
        normals.push(if length > 0.0 { [normal[0] / length, normal[1] / length, normal[2] / length] } else { [0.0; 3] });
        *areas.entry(*tag).or_insert(0.0) += 0.5 * length;
    }
    let (faces, body) = conditions(supports, loads, &areas, material.density)?;
    let on_surface = Surface { normals: &normals, tags: &tags, faces: &faces };
    let feature = grid::feature_flags(surface);
    let on_grid = grid::Triangles { corners: &triangles, normals: &normals, across: surface.neighbors(), feature: &feature };

    // The cells: cut where they own a piece of the surface, else by their centre. The inside
    // test reads the triangles the grid sorts and the cells integrate, moved onto the grid
    // planes they are close to: one geometry for every decision.
    let solid = Solid::new(&triangles)?;
    let sorted = grid::sort_surface(&grid, &triangles)?;
    // What a face carries is integrated over its pieces, so a triangle no cell owns
    // ([`grid::Sorted::unowned`]) would drop its share of a support or a load without a word.
    // (Two sides of the part moved onto one plane inside the grid are both owned, by the cells
    // on either side: such a wall has no volume, and what it carries goes to those cells.)
    if let Some(face) = sorted.unowned.iter().filter_map(|t| tags.get(*t as usize)).find(|tag| faces.contains_key(tag)) {
        return Err(Error::Invalid(format!(
            "a part of face {face}, which carries a support or a load, is held by no cell: the surface is oriented inward there, or the part is thinner there than the cells tell apart (use a smaller cell size)"
        )));
    }
    let kinds = fieldcraft_parallel::map_grained(grid.len(), GRAIN, |c| -> Result<Kind> {
        if sorted.cut.get(c) == Some(&true) {
            return Ok(Kind::Cut);
        }
        Ok(if solid.contains(grid.centre(grid.coords(c)))? { Kind::Inside } else { Kind::Outside })
    })
    .into_iter()
    .collect::<Result<Vec<Kind>>>()?;

    // The limits, before anything is sized by the cells that carry unknowns. A mode is shared by
    // eight cells at most and a pair of modes too, so `active` cells have at least active · m / 8
    // modes of three unknowns, and their stiffness at least 9 · active · m² / 8 entries.
    let active = kinds.iter().filter(|kind| **kind != Kind::Outside).count();
    let too_many =
        |unknowns: usize| Error::Limit(format!("{unknowns} unknowns; the limit is {} (use a larger cell size or a lower degree)", limits.max_dofs));
    let too_large = |entries: usize| {
        Error::Limit(format!(
            "the stiffness would have {entries} entries or more; the limit is {MAX_MATRIX_ENTRIES} (use a larger cell size or a lower degree)"
        ))
    };
    let at_least = active.saturating_mul(m) / 8;
    if at_least.saturating_mul(3) > limits.max_dofs {
        return Err(too_many(at_least.saturating_mul(3)));
    }
    if active.saturating_mul(m * m) / 8 > MAX_MATRIX_ENTRIES / 9 {
        return Err(too_large((active.saturating_mul(m * m) / 8).saturating_mul(9)));
    }

    // The unknowns, numbered in a fill-reducing order.
    let mut space = Space::new(&grid, &kinds, &shapes.modes);
    if space.active.is_empty() {
        return Err(Error::Invalid("no cell holds material: the surface must be closed and oriented outward".into()));
    }
    let unknowns = 3 * space.count;
    if unknowns > limits.max_dofs {
        return Err(too_many(unknowns));
    }
    // Nested dissection by elements: the functions of a cell all couple, so a separator is
    // the functions two groups of cells share, not a layer of functions through the cells.
    let order = {
        let lists: Vec<&[usize]> = space.cell_modes.chunks(m).collect();
        let centres: Vec<[f64; 3]> = space.active.iter().map(|index| grid.centre(grid.coords(*index))).collect();
        element_dissection(space.count, &lists, &centres)
    };
    space.renumber(&order)?;
    let layout = DofLayout::uniform(0..space.count as u32, DofSet::TRANSLATIONS);
    if layout.dofs() != unknowns {
        return Err(Error::Internal("the layout does not hold three unknowns per mode".into()));
    }
    let mut stiffness = {
        // Nine entries for each pair of modes that share a cell.
        let lists: Vec<&[usize]> = space.cell_modes.chunks(m).collect();
        let graph = NodeGraph::bounded(space.count, &lists, MAX_MATRIX_ENTRIES / 9).map_err(|pairs| too_large(pairs.saturating_mul(9)))?;
        graph.zero_matrix(&layout)
    };
    let mut load = vec![0.0; unknowns];

    // A cell wholly inside the part: every one has this matrix.
    let rule = gauss_legendre(p + 1);
    // 2p + 1 points: the second of a cut cell's three rules, and the rule of the reactions.
    let surface_rule = gauss_legendre(2 * p + 1);
    let third_rule = gauss_legendre(3 * p + 2);
    // The rule of a supported or loaded piece of surface, exact on an inclined one.
    let piece_rule = cell::piece_rule(p);
    let mut whole = Vec::with_capacity(m);
    for (z, wz) in &rule {
        for (y, wy) in &rule {
            for (x, wx) in &rule {
                whole.push(QuadPoint { xi: [*x, *y, *z], weight: wx * wy * wz, inside: true });
            }
        }
    }
    let body_load =
        |shape_integrals: &[f64]| -> Vec<f64> { (0..n).map(|row| body[row % 3] * shape_integrals.get(row / 3).copied().unwrap_or(0.0)).collect() };
    let (reference_stiffness, reference_load) = {
        let mut scratch = Scratch::default();
        let reference = cell::integrate(&shapes, &whole);
        (cell::stiffness(&shapes, h, &reference.inside, &lame, &mut scratch), body_load(&cell::body(&shapes, h, &reference.inside, &mut scratch)))
    };

    let outside_material = fictitious_material(&lame, fictitious);
    let cut_cell = |slot: usize| -> Result<Option<CutCell>> {
        let Some(&index) = space.active.get(slot) else { return Err(Error::Internal("an active cell is missing".into())) };
        if kinds.get(index) != Some(&Kind::Cut) {
            return Ok(None);
        }
        let ijk = grid.coords(index);
        let corner = grid.lo(ijk);
        let touching = sorted.touching.get(index).map(Vec::as_slice).unwrap_or_default();
        let pieces = sorted.pieces.get(index).map(Vec::as_slice).unwrap_or_default();
        // From its triangles, exactly; by quadrature where its position does not decide that
        // with certainty.
        let from_triangles =
            exact::integrate(&shapes.tables, corner, grid.hi(ijk), touching, &on_grid, &solid, [&surface_rule[..], &third_rule[..]])?;
        let exact = from_triangles.is_some();
        let (volume, points, depth_limited) = match from_triangles {
            Some((volume, points)) => (volume, points, false),
            None => {
                let mut volume = cell::Volume::new(&shapes);
                let rules = [&rule[..], &surface_rule[..], &third_rule[..]];
                let (points, depth_limited) =
                    grid::visit_cut_quadrature(corner, h, touching, &on_grid, &solid, rules, options.depth, MAX_CELL_POINTS, |point| {
                        volume.add(&point)
                    })?;
                (volume, points, depth_limited)
            }
        };
        let mut scratch = Scratch::default();
        let mut stiffness = cell::stiffness(&shapes, h, &volume.inside, &lame, &mut scratch);
        if !volume.outside.is_zero() {
            let outside = cell::stiffness(&shapes, h, &volume.outside, &outside_material, &mut scratch);
            for (total, fictitious) in stiffness.iter_mut().zip(&outside) {
                *total += fictitious;
            }
        }
        let mut load = body_load(&cell::body(&shapes, h, &volume.inside, &mut scratch));
        let boundary = cell::boundary(&shapes, corner, h, pieces, &on_surface, &lame, &piece_rule, &mut scratch);
        for (total, surface_load) in load.iter_mut().zip(&boundary.load) {
            *total += surface_load;
        }
        let (mut nitsche, mut estimate) = (0.0, Estimate::Settled);
        if !boundary.traction.is_empty() {
            (nitsche, estimate) = cell::nitsche_parameter(&shapes, &stiffness, &boundary.traction).ok_or_else(|| {
                Error::Singular(format!(
                    "cell ({}, {}, {}) holds so little material that its stiffness is singular to working precision (move the grid with the offset, or raise the fictitious stiffness)",
                    ijk[0], ijk[1], ijk[2]
                ))
            })?;
            for ((total, consistency), penalty) in stiffness.iter_mut().zip(&boundary.consistency).zip(&boundary.penalty) {
                *total += consistency + nitsche * penalty;
            }
            for ((total, consistency), penalty) in load.iter_mut().zip(&boundary.consistency_load).zip(&boundary.penalty_load) {
                *total += consistency + nitsche * penalty;
            }
        }
        Ok(Some(CutCell {
            stiffness,
            load,
            nitsche,
            estimate,
            volume: 0.125 * h * h * h * volume.inside.total(),
            points,
            exact,
            depth_limited,
            inside: volume.inside,
        }))
    };

    // Assembly, cells in order.
    let mut stats = Stats {
        cells: grid.cells,
        inside_cells: 0,
        cut_cells: 0,
        unknowns,
        exact_cells: 0,
        depth_limited_cells: 0,
        quadrature_points: 0,
        factor_entries: 0,
        volume: 0.0,
        surface_volume: surface.volume(),
        smallest_fraction: 1.0,
        largest_nitsche: 0.0,
        unsettled_parameters: 0,
        bounded_parameters: 0,
        fictitious,
    };
    let mut nitsche = vec![0.0; space.active.len()];
    let mut inside: Vec<Option<Moments>> = vec![None; space.active.len()];
    for block in fieldcraft_parallel::blocks(space.active.len(), block_size) {
        let first = block.start;
        let cells = fieldcraft_parallel::map(block.len(), |i| cut_cell(first + i));
        for (i, cut) in cells.into_iter().enumerate() {
            let cut = cut?;
            let slot = first + i;
            let nodes = space.cell(slot);
            let (cell_stiffness, cell_load) = match &cut {
                Some(cut) => (&cut.stiffness, &cut.load),
                None => (&reference_stiffness, &reference_load),
            };
            add_block(&mut stiffness, &layout, nodes, DofSet::TRANSLATIONS, cell_stiffness)?;
            for (a, mode) in nodes.iter().enumerate() {
                for i in 0..3 {
                    if let (Some(total), Some(value)) = (load.get_mut(3 * mode + i), cell_load.get(3 * a + i)) {
                        *total += value;
                    }
                }
            }
            match cut {
                Some(cut) => {
                    stats.cut_cells += 1;
                    stats.exact_cells += usize::from(cut.exact);
                    stats.depth_limited_cells += usize::from(cut.depth_limited);
                    stats.quadrature_points += cut.points;
                    stats.volume += cut.volume;
                    stats.smallest_fraction = stats.smallest_fraction.min(cut.volume / (h * h * h));
                    stats.largest_nitsche = stats.largest_nitsche.max(cut.nitsche);
                    stats.unsettled_parameters += usize::from(cut.estimate == Estimate::Unsettled);
                    stats.bounded_parameters += usize::from(cut.estimate == Estimate::Bound);
                    if let Some(parameter) = nitsche.get_mut(slot) {
                        *parameter = cut.nitsche;
                    }
                    if let Some(moments) = inside.get_mut(slot) {
                        *moments = Some(cut.inside);
                    }
                }
                None => {
                    stats.inside_cells += 1;
                    stats.volume += h * h * h;
                }
            }
        }
    }

    // The solution.
    // The factorization reads the lower triangle, and the matrix is not needed after it is
    // copied there.
    let columns = UpperColumns::from_symmetric(&stiffness);
    drop(stiffness);
    let factor = Factor::new(&columns, limits.max_factor_entries).map_err(factor_error)?;
    drop(columns);
    stats.factor_entries = factor.entries();
    let mut u = load;
    factor.solve(&mut u)?;
    drop(factor);
    if u.iter().any(|x| !x.is_finite()) {
        return Err(Error::Singular("the solution is not finite: the stiffness is singular to working precision".into()));
    }

    // The strain energy of the part: ½ uᵀ K u cell by cell, with the stiffness of the part alone.
    let mut strain_energy = 0.0;
    for block in fieldcraft_parallel::blocks(space.active.len(), block_size) {
        let first = block.start;
        let energies = fieldcraft_parallel::map(block.len(), |i| {
            let slot = first + i;
            let local = local_unknowns(space.cell(slot), &u);
            let own;
            let k = match inside.get(slot).and_then(Option::as_ref) {
                Some(moments) => {
                    own = cell::stiffness(&shapes, h, moments, &lame, &mut Scratch::default());
                    &own
                }
                None => &reference_stiffness,
            };
            let mut energy = 0.0;
            for (row, x) in k.chunks_exact(n).zip(&local) {
                energy += x * row.iter().zip(&local).map(|(a, b)| a * b).sum::<f64>();
            }
            0.5 * energy
        });
        for energy in energies {
            strain_energy += energy;
        }
    }
    drop(inside);

    // The reactions of the supported faces.
    let pieces_of = |slot: usize| space.active.get(slot).and_then(|index| sorted.pieces.get(*index)).map(Vec::as_slice).unwrap_or_default();
    let supported: Vec<usize> = (0..space.active.len()).filter(|slot| on_surface.supports(pieces_of(*slot))).collect();
    let mut reactions: BTreeMap<u32, [f64; 3]> = BTreeMap::new();
    for block in fieldcraft_parallel::blocks(supported.len(), block_size) {
        let first = block.start;
        let cells = fieldcraft_parallel::map(block.len(), |i| {
            let mut own: BTreeMap<u32, [f64; 3]> = BTreeMap::new();
            let Some(&slot) = supported.get(first + i) else { return own };
            let Some(&index) = space.active.get(slot) else { return own };
            let local = local_unknowns(space.cell(slot), &u);
            let parameter = nitsche.get(slot).copied().unwrap_or(0.0);
            cell::reaction(&shapes, grid.lo(grid.coords(index)), h, pieces_of(slot), &on_surface, &lame, &surface_rule, parameter, &local, &mut own);
            own
        });
        // Cell by cell, in order.
        for own in cells {
            for (face, force) in own {
                let total = reactions.entry(face).or_insert([0.0; 3]);
                for i in 0..3 {
                    total[i] += force[i];
                }
            }
        }
    }
    let reactions = reactions.into_iter().map(|(face, force)| Reaction { face, force }).collect();

    Ok(Solution { grid, shapes, lame, slot: space.slot, cell_modes: space.cell_modes, u, stats, strain_energy, reactions })
}
