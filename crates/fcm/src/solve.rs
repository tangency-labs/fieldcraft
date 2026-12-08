//! The linear static step on the grid: from a face-tagged surface, a material, supports and
//! loads to the displacement and stress anywhere in the part.

use std::borrow::Cow;
use std::cell::{Cell, RefCell};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use fieldcraft_fem::{DofLayout, DofSet};
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_solver::Limits;
use fieldcraft_solver::cholesky::{Factor, FactorError, PIVOT_TOLERANCE, UpperColumns};
use fieldcraft_solver::ordering::element_dissection;
use fieldcraft_solver::sparse::{Csr, NodeGraph, add_block};

use crate::bonds::Joints;
use crate::cell::{self, Face, Hold, Lame, Shapes, Surface};
use crate::dense::Estimate;
use crate::gauss::gauss_legendre;
use crate::grid::{self, Grid, MAX_DEPTH, MAX_REFINE, Piece, QuadPoint, Triangles, cross, dot, sub};
use crate::inside::Solid;
use crate::islands::{self, CutLeaf, Held, Sheets};
use crate::legendre::MAX_DEGREE;
use crate::moments::Scratch;
use crate::refine::{Map, Node, Tree};
use crate::schwarz::Schwarz;
use crate::space::{Kind, NONE, Space, highest, local_modes, places};
use crate::{Error, Result};
use crate::{condense, iterative, schwarz};

/// Cells of the grid, at most (most of them outside the part). The cells made by dividing for
/// the surface's curvature and for the rounds that follow the solution are as many again at
/// most, and dividing where gaps end stops before the cells of the tree (the grid's cells that
/// hold material and all they were divided into) are more than twice as many.
const MAX_CELLS: usize = 4_000_000;
/// Entries of the sparse stiffness, at most (8 bytes each for the values and the column
/// indices: 2.9 GB).
const MAX_MATRIX_ENTRIES: usize = 180_000_000;
/// Quadrature points of one cut cell left to the octree, at most: its points grow eightfold with
/// every level. A cell integrated from its triangles (`exact.rs`) is not counted against this:
/// it takes a fixed number of points for each triangle that touches it, so its points are
/// bounded by the surface, as sorting the surface into the cells is. Telling the pieces of
/// material in a cell apart is work besides, more than linear in the number of sheets
/// (`exact.rs`, `islands.rs`), of which a cell of a part has few: it is held to the triangles
/// a cell may look at for it ([`islands::MOST_LINE_LOOKS`]).
const MAX_CELL_POINTS: usize = 4_000_000;
/// Bytes of cell matrices in memory together: the cells are integrated in blocks of as many as
/// fit (a cell's stiffness and its three support matrices), at least one and at most
/// [`MOST_BLOCK`]. The block depends on the degree only, never on the threads, and the cells
/// are assembled in order whatever it is.
pub(crate) const BLOCK_BYTES: usize = 1 << 30;
pub(crate) const MOST_BLOCK: usize = 256;
/// Numbers that the separate pieces of material may keep in all the cut cells of a solve
/// together ([`Options::separate`]): every piece of a cell beyond its first is a set of
/// moments more, (2p + 1)³ numbers. The first set of a cell, and the one of what is outside
/// the part, are there without separate pieces as well and are bounded by the cells. One cell
/// is held to [`islands::MOST_SHEET_NUMBERS`], and the limit on the unknowns counts the pieces
/// only once every cell is integrated; this holds what the cells keep until then. A cap on
/// memory, chosen and derived from nothing: 2²⁷ numbers are 1 GiB, as much as the cell
/// matrices in memory may take ([`BLOCK_BYTES`]). A solve that would keep more is refused.
/// (A round of [`Options::adapt`] has the cells of the round before besides, until its own are
/// integrated.) The bodies of an assembly share it: each has what those before it left
/// ([`Round::hold_islands_to`]).
pub(crate) const ISLAND_NUMBERS: usize = 1 << 27;
/// Cells classified per parallel task.
const GRAIN: usize = 4096;
/// Cells that dividing the ends of gaps may add ([`Options::gaps`]): as many as the cells that
/// hold material and are not divided, or this many where those are fewer. A gap that closes to
/// nothing (two faces that touch along a line, a sphere on a plate) has no width to stop at,
/// and a part of many slits has many roots: the ends of gaps are then resolved as far as this
/// pays for, and [`Stats::holding`] says what is left. The number is a cap on work and a
/// choice, derived from nothing: a larger one divides more cells at the ends of gaps of a
/// small part, a smaller one leaves more of them to [`Stats::holding`].
const GAP_CELLS: usize = 2048;
/// A point this close to a grid plane, as a fraction of the cell size, may be evaluated in the
/// cell on either side.
const NEAR: f64 = 1e-6; // unit-factors: relative to the cell size
/// A cell whose surface turns by the limit ([`Options::turn_limit`]) to within this fraction
/// resolves it: whether a fillet of exactly two cells to the radius is divided is not left to
/// rounding. It is not divided.
const AT_LIMIT: f64 = 1e-6; // unit-factors: relative to the limit

/// A linear elastic, isotropic material, in SI units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Material {
    pub young: f64,
    pub poisson: f64,
    /// Mass per volume, for gravity.
    pub density: f64,
}

impl Material {
    pub(crate) fn lame(&self) -> Result<Lame> {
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

/// How the system of a step is solved ([`Options::solver`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Solver {
    /// Factored where the factor fits its limit ([`Limits::max_factor_entries`]), and iterated
    /// on where it does not, also in a round of [`Options::adapt`] whose factor does not fit.
    #[default]
    Auto,
    /// Factored (a sparse Cholesky factorization): the solution of the system to rounding. A
    /// system whose factor does not fit its limit is refused.
    Factor,
    /// Iterated on, whatever its size: conjugate gradients, to a tolerance.
    Iterate,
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
    /// The levels of local refinement, 0..=[`MAX_REFINE`]; 0 is the grid alone.
    ///
    /// A cell is divided into eight of half its size where the part's surface in it is curved
    /// more tightly than the cell resolves, and the cells around it with it, level by level up
    /// to this number (the multi-level hp method of the crate's documentation: the cells of all
    /// levels carry one conforming basis, with no constraints at the hanging faces). A coarse
    /// grid then resolves a small fillet or hole without fine cells everywhere.
    ///
    /// **Which cells.** The measure is the turning of the surface across one cell: the cell's
    /// size times the largest curvature of the pieces of the surface it holds, as it is
    /// estimated from the surface's facets ([`grid::curvatures`]): the angle the surface's
    /// normal turns by over the length of the cell, which on a fillet or a hole is the cell's
    /// size over the radius. A cut cell across which the surface turns more than the limit of
    /// its degree and basis ([`Options::turn_limit`]) is divided. A sharp edge is no
    /// curvature and divides no cell, and neither does a flat face, so `refine` divides only
    /// where a face is curved and stops by itself once no cut cell turns more than the limit,
    /// when the levels allowed reach that far; where they run out first,
    /// [`Stats::turning_cells`] counts the cells that are left. The cells of its level that
    /// share a face with such a cell are divided with it: the finer functions vanish
    /// on the boundary of the cells that are divided, so the cell that holds the surface would
    /// otherwise be held there, right at the surface wherever the surface meets one of its
    /// faces.
    ///
    /// A divided cut cell that is left to the quadrature has an octree as much shallower as
    /// the cell is smaller ([`Options::depth`] less its level), so its smallest boxes are those
    /// of the grid's cell; from the level of the depth on it has no octree.
    ///
    /// Levels whose cells the coordinates do not resolve are refused: the levels of this, of
    /// [`Options::adapt`] and, with [`Options::separate`], of [`Options::gaps`] together,
    /// [`MAX_REFINE`] at most.
    pub refine: usize,
    /// The turning of the surface across one cell, in radians, above which [`Options::refine`]
    /// divides the cell: the cell's size over the radius of a fillet or a hole, so one over the
    /// cells a radius is to have. `None` is the limit of the degree and the basis
    /// ([`Options::TURN`], [`Options::TURN_TRUNK`]).
    pub turn: Option<f64>,
    /// Whether material that one cell holds in separate pieces has unknowns of its own in each
    /// piece ([`crate::islands`]): the two flanges of a sheet metal corner, the two jaws of a
    /// slit clamp, the two sides of a gap narrower than a cell. Two neighbouring cells that
    /// hold the two sides of a gap between them, with no material through the face they share,
    /// are told apart as well. Off, a cell is one polynomial whatever it holds, and such a gap
    /// is solved as if it were welded shut wherever a cell reaches across it.
    ///
    /// The sheets of surface in every cut cell and the faces between cells are looked at
    /// either way. Where no cell holds several pieces and material goes on through every face
    /// that two cells that hold material share, the unknowns and their numbering are those of
    /// the option off (a cell that holds several sheets of surface around one piece of
    /// material adds its integrals up sheet by sheet, `exact.rs`). A cell that cuts through a
    /// hole can hold the material on its two sides as two pieces; that is told apart too, and
    /// adds unknowns there. A piece of material that is connected to nothing else leaves the
    /// system singular; the step is then solved with the pieces joined, and [`Stats::joined`]
    /// says so.
    ///
    /// A support or a load acts on the piece of material its face bounds. That is not always
    /// told: a piece of surface with material behind it that is too thin to be told from none
    /// bounds no material the cell has. It is put with the cell's largest piece, or with its
    /// only one, and [`Stats::unplaced_pieces`] counts those pieces. Where such a piece of
    /// surface is supported or loaded, the step is refused as one past a limit; a round of
    /// [`Options::adapt`] that runs into it is left out ([`Stats::left_out`]).
    pub separate: bool,
    /// The levels of refinement at the root of a gap, 0..=[`MAX_REFINE`]; 0 for none.
    ///
    /// Where a gap ends inside a cell (a slit, the relief at a sheet metal corner), the cell
    /// holds one piece of material and its polynomial joins the two sides of the gap for as far
    /// as the cell reaches along it: nothing tells them apart there ([`Options::separate`]
    /// does where a cell holds the two sides and not the root). So the cells whose functions hold
    /// the two sides of a gap together are divided while they are more than [`Options::GAP`]
    /// widths of the gap across, down to this many levels below the finest cells the other
    /// options ask for (level `refine + adapt + gaps`, [`MAX_REFINE`] at most): the stretch
    /// along which the sides are joined shrinks to that, and nothing else is divided for it.
    /// A round divides those cells one level, and there are as many rounds as this number and
    /// the deepest level the part has before them, so a root can stop short of that level.
    /// Nothing is divided for it without [`Options::separate`], or when the pieces had to be
    /// joined ([`Stats::joined`]). The cells this may add are bounded, and [`Stats::gap_cells`]
    /// counts the ones it did add. When the step reaches a limit after such cells were added,
    /// it is solved again with a level less, down to none, and [`Stats::dropped_gap_levels`]
    /// counts the levels given up. A limit reached before any was added is the step's own and
    /// is returned as it is (the unknowns of the cells without them are counted first); so is
    /// the refusal of a support or a load on a piece of surface that nothing places
    /// ([`Options::separate`]) in a cell that was there without them. [`Stats::holding`]
    /// counts the cells that are left holding the sides of a gap together over more than twice
    /// those widths.
    ///
    /// The width of a gap is the least distance between pieces of surface of its two sides
    /// that face each other, their normals more than a right angle apart: a wall that goes on
    /// from one cell into the next is no gap, nor is a corner that opens by a right angle or
    /// wider.
    pub gaps: usize,
    /// Rounds of refinement that follow the solution, 0..=[`MAX_REFINE`]; 0 for none.
    ///
    /// [`Options::refine`] divides cells where the surface is curved, whether or not anything
    /// happens there: every bend of a sheet metal part and every hole, when one bend carries
    /// the load. A round of this divides the cells the *solution* is least resolved in, and
    /// solves again. How well a cell resolves the solution is read from the solution itself:
    /// the strain energy of the part of it that only the functions of the highest degree carry
    /// in that cell, those the degree below lacks in the same basis (the hierarchic indicator
    /// of the p-version: B. Szabó, I. Babuška, *Finite Element Analysis*, Wiley 1991; a field
    /// the lower degrees represent has none), or the cell's whole strain energy where that is
    /// less: both bound what the lower degrees leave of the solution in the cell, by dropping
    /// the highest functions or all of them. The second, which is added here to the indicator
    /// of the book, keeps a cell that holds a sliver of material, where the highest functions
    /// and the lower ones carry large parts that cancel, from taking a round's share alone and
    /// ending the rounds as settled when dividing it changes nothing. At degree 1 there is no
    /// degree below the highest, and the indicator is the cell's whole strain energy. The
    /// indicator chooses cells to divide; the degree stays the same in all of them. The cells
    /// that carry [`Options::share`] of the sum, largest first, are divided (W. Dörfler, *A
    /// convergent adaptive algorithm for Poisson's equation*, SIAM J. Numer. Anal.
    /// 33(3):1106–1124, 1996). A round divides leaves of the solution before it once, so the
    /// cells it makes for the solution are at most one level deeper than that solution's
    /// deepest, and a stress that is singular (a sharp re-entrant edge, the end of a support)
    /// takes a round's share and no more. The cells at the ends of gaps are another matter:
    /// every solve of a round divides those again as far as [`Options::gaps`] says, which is
    /// to the finest level the options allow (`refine + adapt + gaps`, [`MAX_REFINE`] at most)
    /// from the first round on. A cell of that finest level is not divided again and takes no
    /// part in the sum. A round whose
    /// step would pass a limit, or could not be solved, is left out, and the solution before
    /// it is the result ([`Stats::left_out`]). The rounds also end when no cell is left to
    /// divide, and when one has settled ([`Options::settle`]). [`Stats::rounds`] counts the
    /// rounds that were solved, and [`Stats::settled`] is how much the last one still changed
    /// the strain energy.
    ///
    /// The indicator ranks the cells of one solution; it is not a measure of the error. Summed
    /// over the part it is no fraction of the strain energy: in a cell that holds a thin slab
    /// of material the functions of the highest degree and the lower ones carry large parts
    /// that cancel. And it follows the energy, not a stress peak: what resolves the stress at a
    /// hole or a fillet is dividing the cells there ([`Options::refine`]). The two work
    /// together: `refine` for what the surface shows, the rounds for what only the solution
    /// does.
    pub adapt: usize,
    /// The rounds of [`Options::adapt`] end once √|ΔU / U| of one is no more than this, with
    /// the strain energies of the two solutions: an indicator of how far the round moved the
    /// solution, relative to it. It is the change in the energy norm only for Galerkin
    /// solutions of one form in nested spaces ([`Solution::change_from`]); between rounds the
    /// form changes with the cells (a divided cut cell is integrated anew, and the parameter
    /// of a weak support is each cell's own), so it is not that change exactly. At 0 only a
    /// round that leaves the strain energy as it was ends them for this; the rounds then run
    /// until all asked for are done, no cell is left to divide or one is left out
    /// ([`Options::adapt`]).
    /// What a round moves the solution by is not what is left of the error: a round that
    /// divides few cells moves it little, and the next may move it more (`tests/lame.rs`).
    pub settle: f64,
    /// The share of the indicator's sum whose cells a round of [`Options::adapt`] divides, in
    /// (0, 1) ([`Options::SHARE`]).
    pub share: f64,
    /// How the system is solved: factored (to rounding, in memory that grows faster than the
    /// system and is capped by [`Limits::max_factor_entries`]) or iterated on (conjugate
    /// gradients with a two-level Schwarz preconditioner, after the elements' own unknowns
    /// are condensed out; `iterative.rs`, `docs/architecture.md`).
    ///
    /// The iteration stops where its estimate of the error left is no more than η² of the
    /// energy found; η² is the smallest fictitious stiffness of the step's parts
    /// ([`Stats::fictitious`]), and [`Options::FICTITIOUS`] where that is larger. That energy
    /// is the system's (half of [`Stats::load_work`]), with the fictitious stiffness and the
    /// weak supports in it, and the estimate is no bound of the error left: the strain energy
    /// of a part follows the error to first order, about 2η of itself, and is not known to η².
    ///
    /// Work, worst case: the setup (condensation, the preconditioner's coarse and block
    /// factors, whose entries count against the limit), steps costing at most the
    /// multiplications W of factoring the condensed system, rounded up to a whole step, then
    /// the factorization itself where it has not stopped ([`Stats::refactored`]; refused where
    /// its factor does not fit), then the recovery of the own unknowns: about 2 W plus the
    /// setup, not one factorization's work.
    ///
    /// Singular systems are refused on either path, though not the same ones. The parts of an
    /// assembly are one system: parts that ask for different solvers are refused.
    pub solver: Solver,
}

impl Options {
    /// The share of the indicator's sum whose cells a round of [`Options::adapt`] divides
    /// ([`Options::share`]): the bulk parameter θ of W. Dörfler, *A convergent adaptive
    /// algorithm for Poisson's equation*, SIAM J. Numer. Anal. 33(3):1106–1124, 1996. A small
    /// share divides few cells a round and needs many rounds, each a whole solve; a large one
    /// divides cells that did not need it. One half is the largest share for which optimal rates
    /// are reported as observed: "each adaptivity parameter 0 < θ ≤ 0.5 yields optimal
    /// convergence rates in the asymptotic regime" (C. Carstensen, M. Feischl, M. Page,
    /// D. Praetorius, *Axioms of adaptivity*, Comput. Math. Appl. 67(6):1195–1253, 2014, as
    /// quoted by L. Diening, C. Kreuzer, *On the threshold condition for Dörfler marking*,
    /// arXiv:2003.10940, 2020). The value is taken from there and from no result of this solver.
    pub const SHARE: f64 = 0.5;
    /// A cell that holds the root of a gap is divided while it is more than this many widths
    /// of the gap across ([`Options::gaps`]): a gap at least half as wide as a cell is taken as
    /// resolved by the cell, at every level, which is also how far apart the sides of a gap are
    /// looked for (half a cell of the grid, `islands.rs`). It is a choice of resolution and was
    /// not fitted to a result; what dividing those cells buys is measured on a fork pulled by
    /// one prong (`tests/gap.rs`).
    pub const GAP: f64 = 2.0;
    /// The default degree, a starting point and no constant of the method: degree 2 stiffens as
    /// Poisson's ratio approaches one half (MacNeal–Harder's thick cylinder is 5 to 8.5 % short
    /// there and within 0.3 % from degree 3 on, `tests/benchmarks.rs`), and every degree more
    /// adds to the modes of a cell (27, 64 and 125 at degrees 2, 3 and 4).
    pub const DEGREE: usize = 3;
    /// The turning of the surface across one cell, in radians, that a cell of the tensor
    /// product resolves, by its degree: 1 to 5, and 6 or more. It is one over the cells a radius
    /// of curvature needs: 32, 16, 4 and, from degree 4 on, 2.
    ///
    /// Each is the coarsest of 1, 2, 4, … cells a radius at which the stress on a spherical
    /// cavity in a body pulled along one axis is within 2 % of its closed form wherever the
    /// grid lies (J. N. Goodier, *Concentration of stress around spherical and cylindrical
    /// inclusions and flaws*, J. Appl. Mech. 1(2):39–44, 1933); 2 % is the tolerance the
    /// oracle's stress concentrations have (`tests/oracle/kirsch-plate`). `tests/turning.rs`
    /// is that case and asserts the table at degrees 1 to 5; higher degrees take the limit of
    /// degree 5 and are not checked.
    pub const TURN: [f64; 6] = [1.0 / 32.0, 1.0 / 16.0, 0.25, 0.5, 0.5, 0.5];
    /// The same for the trunk space ([`Basis::Trunk`]), by its degree: 1 to 5, and 6 or more.
    /// It needs more cells a radius than the tensor product at degrees 4 and 5: 32, 16, 4, 4, 4
    /// and, from degree 6 on, 2. `tests/turning.rs` asserts the table at degrees 2 to 6;
    /// higher degrees take the limit of degree 6 and are not checked, and at degree 1 the two
    /// spaces are one.
    pub const TURN_TRUNK: [f64; 6] = [1.0 / 32.0, 1.0 / 16.0, 0.25, 0.25, 0.25, 0.5];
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
        Options {
            cell_size,
            degree: Options::DEGREE,
            depth: Options::DEPTH,
            fictitious: Options::FICTITIOUS,
            offset: [0.0; 3],
            basis: Basis::Tensor,
            refine: 0,
            turn: None,
            separate: true,
            gaps: 0,
            adapt: 0,
            settle: 0.0,
            share: Options::SHARE,
            solver: Solver::Auto,
        }
    }

    /// The turning of the surface across a cell above which [`Options::refine`] divides the
    /// cell: [`Options::turn`], or the limit of the degree and the basis ([`Options::TURN`],
    /// [`Options::TURN_TRUNK`]).
    pub fn turn_limit(&self) -> f64 {
        let [one, two, three, four, five, more] = match self.basis {
            Basis::Tensor => Options::TURN,
            Basis::Trunk => Options::TURN_TRUNK,
        };
        self.turn.unwrap_or(match self.degree {
            0 | 1 => one,
            2 => two,
            3 => three,
            4 => four,
            5 => five,
            _ => more,
        })
    }

    /// The finest level a cell can have: the levels at curved faces, one for each round that
    /// follows the solution, and the levels where gaps end when pieces are told apart,
    /// [`MAX_REFINE`] at most. The surface is moved onto the planes of that level, and no cell is
    /// divided past it.
    pub fn finest(&self) -> usize {
        let gaps = if self.separate { self.gaps } else { 0 };
        self.refine.saturating_add(self.adapt).saturating_add(gaps).min(MAX_REFINE)
    }

    pub(crate) fn check(&self) -> Result<()> {
        if !(self.share > 0.0 && self.share < 1.0) {
            return Err(Error::Invalid(format!("a share of {} of the indicator is not in (0, 1)", self.share)));
        }
        if self.turn.is_some_and(|turn| !(turn > 0.0 && turn.is_finite())) {
            return Err(Error::Invalid(format!("a turning of {:?} radians a cell is no limit", self.turn)));
        }
        for (name, levels) in [("refine", self.refine), ("gaps", self.gaps), ("adapt", self.adapt)] {
            if levels > MAX_REFINE {
                return Err(Error::Invalid(format!("`{name}` of {levels} is above {MAX_REFINE}, the most levels of refinement")));
            }
        }
        if !(self.settle >= 0.0 && self.settle.is_finite()) {
            return Err(Error::Invalid(format!("the change that ends the rounds of refinement, {}, is not a number from 0 on", self.settle)));
        }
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
    /// Cells wholly inside the part (with refinement, of any level and not divided: [`Stats::levels`]).
    pub inside_cells: usize,
    /// Cells the surface cuts (with refinement, of any level and not divided).
    pub cut_cells: usize,
    /// Unknowns of the system.
    pub unknowns: usize,
    /// Cut cells integrated from their triangles (`exact.rs`); the others are left to the
    /// quadrature of [`crate::grid`], for one of the reasons `exact.rs` gives.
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
    /// Entries of the stiffness, as the factorization counts them.
    pub stiffness_entries: usize,
    /// Entries of the Cholesky factor the system was solved with. Where the iteration gave
    /// the solution ([`Options::solver`]) they are the entries of the preconditioner's
    /// factors, and where it gave way ([`Stats::refactored`]) those of the factor of the
    /// system without the elements' own unknowns.
    pub factor_entries: usize,
    /// The volume of the part as the cells hold it.
    pub volume: f64,
    /// The volume the surface encloses: the difference to `volume` is the error of the cells'
    /// integration.
    pub surface_volume: f64,
    /// The smallest fraction of a cut cell's own volume that it holds in material; in a cell
    /// that holds several pieces, that one of its pieces holds (the conditioning of the system
    /// degrades as it falls).
    pub smallest_fraction: f64,
    /// The largest Nitsche parameter of a cell that is held, a stiffness per area: held by a
    /// support, or by a bond that takes this body's traction ([`crate::Bond`]), so a body of an
    /// assembly that has no support of its own has one where it gives a bond its traction, and
    /// none where it only takes another body's. A cell has one parameter for all that holds
    /// it, a support and a bond together too.
    pub largest_nitsche: f64,
    /// Held cells (by a support or by such a bond) whose Nitsche parameter comes from an
    /// eigenvalue iteration that used its steps up before it settled (`dense.rs`): the
    /// parameter is then a little smaller than
    /// twice the eigenvalue, by about a hundredth of it as a rule, and it is shown to exceed the
    /// eigenvalue, as every parameter is. A cell that holds several pieces of material has a
    /// parameter for each, and each is counted, here and in the next.
    pub unsettled_parameters: usize,
    /// Held cells, likewise, whose eigenvalue iteration stopped below half the eigenvalue (its
    /// start held next to nothing of the largest eigenvector), so that the parameter is twice an
    /// upper bound of the eigenvalue instead (`dense.rs`). Such a parameter can be well above
    /// what is needed, which costs accuracy at that support or bond and never stability.
    pub bounded_parameters: usize,
    /// The fictitious stiffness the solution was computed with: [`Options::fictitious`], or a
    /// larger fraction when the system was singular to working precision at that one.
    pub fictitious: f64,
    /// The cells that hold material and are not divided, by level of refinement
    /// ([`Options::refine`]): `levels[0]` are cells of the grid, `levels[1]` cells of half
    /// their size, and so on. Their sum is `inside_cells + cut_cells`.
    pub levels: [usize; MAX_REFINE + 1],
    /// The cells that hold material in separate pieces, each of which has unknowns of its own
    /// there ([`Options::separate`]): the two sides of a gap narrower than the cell.
    pub split_cells: usize,
    /// The unknowns that are there because pieces are told apart: three for every function
    /// and every group of cells that has it as an unknown of its own, after the first. They are
    /// in such cells, and where two neighbouring cells hold the two sides of a gap between
    /// them.
    pub separated: usize,
    /// The cells that still hold the two sides of a gap together where it ends, over more than
    /// twice [`Options::GAP`] widths of the gap: [`Options::gaps`] had no level left for them,
    /// or the cells it may add were used up. 0 when the pieces are not told apart. Twice, so
    /// that the count is of the cells one more level would not have resolved either: a cell
    /// between one and two times those widths across is not counted.
    pub holding: usize,
    /// The cells [`Options::gaps`] added where gaps end: seven for every cell it divided,
    /// whether or not they hold material. 0 when the pieces are not told apart.
    pub gap_cells: usize,
    /// The levels of [`Options::gaps`] the step was solved without: with each of them a limit
    /// was reached after cells had been added where gaps end, and the step was solved again
    /// with a level less. 0 when the pieces are not told apart or were joined
    /// ([`Stats::joined`]), where no such level is used.
    pub dropped_gap_levels: usize,
    /// The cells in which the search for the widths of gaps used up the work it may do in one
    /// cell. A gap of such a cell is taken to be as wide as was found by then, or is not
    /// measured: it can be missing from [`Stats::holding`], and [`Options::gaps`] may not
    /// have divided a cell for it. 0 when the pieces are not told apart.
    pub unmeasured_cells: usize,
    /// The pieces of surface that were put with the largest piece of material of their cell,
    /// or with its only one, because the cell could not tell that they bound it
    /// ([`Options::separate`]): the material behind such a piece is too thin there to be told
    /// from none. Above 0 the result has a guess in it: material that goes on through a face
    /// next to such a piece is taken to go on into the largest piece, which can join the two
    /// sides of a gap there, and a point is located the same way. No support or load is on one
    /// (the step would have been refused). 0 when the pieces are not told apart.
    pub unplaced_pieces: usize,
    /// The cut cells across which the surface still turns more than [`Options::turn`] allows
    /// after the levels of [`Options::refine`]: the refinement stopped there for want of a
    /// level, not because the surface was resolved. 0 without that refinement. They are
    /// counted among the cells as they are solved, after any are divided where gaps end.
    pub turning_cells: usize,
    /// Whether the pieces were joined after all: told apart, the system was singular (a piece
    /// that nothing holds), and the step was solved as with [`Options::separate`] off.
    pub joined: bool,
    /// The rounds of refinement that followed the solution ([`Options::adapt`]).
    pub rounds: usize,
    /// The change of the strain energy in the last of those rounds, (U − U_before) / U: how
    /// far the solution still moved. 0 without a round.
    pub settled: f64,
    /// Whether a round of [`Options::adapt`] was left out: with its cells the step would have
    /// passed a limit, or could not be solved.
    pub left_out: bool,
    /// Whether the solution is the iteration's ([`Options::solver`]) and no factorization's:
    /// also where the iteration had nothing to find and took no step, and not where it gave
    /// way ([`Stats::refactored`]).
    pub iterated: bool,
    /// The steps of the iteration the system was solved with ([`Options::solver`]); 0 when it
    /// was factored without one, and when the iteration had nothing to find: no load on the
    /// unknowns it is for, or none of those (every function an element's own).
    pub iterations: usize,
    /// The iteration's estimate ν / ξ at its last step (`iterative.rs`): 1 before
    /// [`crate::STOP_WINDOW`] steps; 0 when the system was factored, had nothing to find, or the
    /// residual fell to its rounding. It is no bound of the error left.
    pub iteration_error: f64,
    /// The ratio of the extreme Ritz values of the iteration's steps: at most the condition
    /// number κ of the preconditioned matrix and near it once the extremes have converged.
    /// [`crate::step_bound`] bounds the steps by κ; at this ratio it holds of the run itself
    /// and says nothing of κ. 1 where nothing was iterated.
    pub iteration_condition: f64,
    /// Of a system that was factored (also after an iteration gave way): the energy of the
    /// correction one step of iterative refinement makes to the solution, relative to its
    /// energy, rᵀK⁻¹r / uᵀf for the residual r = f − K u. It estimates the energy error that
    /// rounding left in the factored solution (to first order, K⁻¹ r through the same factor);
    /// 0 where nothing was factored.
    pub factor_error: f64,
    /// The work of the step's loads on its solution, uᵀf for the whole system (the supports'
    /// and joints' terms included). The iteration's stop is about the system without the
    /// elements' own unknowns, whose uᵀf is smaller by what the loads on those unknowns do
    /// with the others held, f_oᵀ K_oo⁻¹ f_o. No step changes that number, so the work of an
    /// iterate is short by what the stop estimates, and by a smaller share of this work than
    /// of that system's. Unlike the strain energy it has no cross terms with the fictitious
    /// stiffness's energy.
    pub load_work: f64,
    /// Whether the iteration used up its steps before its estimate met the tolerance, and the
    /// system was factored after all: the solution is then the factorization's.
    pub refactored: bool,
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

/// A leaf that holds a point, as [`Solution::locate`] finds it: its node, the element of its
/// first piece of material, the point's natural coordinates in it, its lowest corner and its
/// size, and whether it is wholly inside the part.
#[derive(Debug, Clone, Copy)]
struct Place {
    node: usize,
    first: usize,
    xi: [f64; 3],
    lo: [f64; 3],
    size: f64,
    whole: bool,
}

/// A solved step.
#[derive(Debug, Clone)]
pub struct Solution {
    grid: Grid,
    shapes: Shapes,
    lame: Lame,
    tree: Tree,
    space: Space,
    /// The part as the solve read it: what tells which of the cells on a plane a point of
    /// that plane is read in ([`Solution::locate`]).
    solid: Arc<Solid>,
    /// The cells that hold several islands, by node: the pieces of surface each owns and the
    /// island of each piece ([`islands::island_at`]).
    split: BTreeMap<u32, (Vec<Piece>, Vec<u16>)>,
    /// The fraction of its cell's volume that each element's material holds: the cell's, or
    /// that of the element's island where the cell holds several.
    fractions: Vec<f64>,
    /// Three displacement coefficients per mode.
    u: Vec<f64>,
    pub stats: Stats,
    /// For each element, the indicator of [`Options::adapt`]: the strain energy of what only
    /// the functions of the highest degree carry in its cell, or the cell's whole strain energy
    /// where that is less, and at degree 1.
    surplus: Vec<f64>,
    /// The strain energy of the part, ½ ∫ σ : ε dV.
    pub strain_energy: f64,
    /// The reaction of every supported face, by face tag.
    pub reactions: Vec<Reaction>,
}

impl Solution {
    /// The cells to divide next ([`Options::adapt`]): the leaves that carry the share `share` of
    /// the indicator's sum, largest first, each by its level and its place, with the cells
    /// above it (a cell is divided only when the cells above it are). A leaf is divided whole,
    /// so its indicator is the sum over the pieces of material it holds. No cell of the level
    /// `finest` is among them ([`Options::finest`]).
    fn least_resolved(&self, share: f64, finest: usize) -> BTreeSet<(u8, [u32; 3])> {
        // The leaves in the order of their elements, which follow one another for the pieces
        // of one leaf ([`Space::element`]), each with its indicator.
        let mut leaves: Vec<(usize, u32, f64)> = Vec::new();
        for (element, surplus) in self.surplus.iter().enumerate() {
            let Some(&node) = self.space.elements.get(element) else { continue };
            let surplus = if surplus.is_finite() { *surplus } else { 0.0 };
            match leaves.last_mut() {
                Some((_, last, sum)) if *last == node => *sum += surplus,
                _ => leaves.push((leaves.len(), node, surplus)),
            }
        }
        // A cell that cannot be divided again takes no part: the share is of what the others
        // carry.
        let cell_of = |node: u32| self.tree.nodes.get(node as usize).filter(|cell| usize::from(cell.level) < finest);
        let total: f64 = leaves.iter().filter(|(_, node, _)| cell_of(*node).is_some()).map(|(_, _, surplus)| *surplus).sum();
        // Largest first, the lower leaf first among equals.
        leaves.sort_by(|a, b| b.2.total_cmp(&a.2).then(a.0.cmp(&b.0)));
        let mut marked = BTreeSet::new();
        let mut sum = 0.0;
        for (_, node, surplus) in leaves {
            if !(surplus > 0.0) {
                continue;
            }
            let Some(cell) = cell_of(node) else { continue };
            if !(sum < share * total) {
                break;
            }
            sum += surplus;
            for up in 0..=cell.level {
                marked.insert((cell.level - up, cell.ijk.map(|i| i >> up)));
            }
        }
        marked
    }

    /// Gives `found` the leaves under `node` that hold the point `x` and hold material, one
    /// after another until it says to stop (which is then returned). A point within [`NEAR`]
    /// of a child's size of the plane between two children is in both: the plane is the one
    /// the children have ([`Grid::fine_plane`]), as [`Grid::holding`] reads the grid's own.
    fn descend(&self, node: usize, x: [f64; 3], found: &mut dyn FnMut(Place) -> bool) -> bool {
        let Some(cell) = self.tree.nodes.get(node) else { return false };
        let (level, at) = (usize::from(cell.level), cell.position());
        if cell.is_leaf() {
            let Some(first) = self.space.element_of.get(node).copied().filter(|element| *element != NONE && cell.material()) else {
                return false;
            };
            // From the cell's own corner, as its surface pieces and its quadrature are.
            let (lo, size) = (self.grid.fine_lo(level, at), self.grid.step(level));
            let xi = [0, 1, 2].map(|a| 2.0 * (x[a] - lo[a]) / size - 1.0);
            return found(Place { node, first: first as usize, xi, lo, size, whole: cell.kind == Kind::Inside });
        }
        let near = NEAR * self.grid.step(level + 1);
        let mut halves = [[None; 2]; 3];
        for a in 0..3 {
            // From the plane between the children.
            let from_middle = x[a] - self.grid.fine_plane(a, level + 1, 2 * at[a] + 1);
            let upper = usize::from(from_middle >= 0.0);
            halves[a] = [Some(upper), (from_middle.abs() < near).then_some(1 - upper)];
        }
        for k in halves[2].into_iter().flatten() {
            for j in halves[1].into_iter().flatten() {
                for i in halves[0].into_iter().flatten() {
                    if self.descend(cell.children as usize + i + 2 * j + 4 * k, x, found) {
                        return true;
                    }
                }
            }
        }
        false
    }

    /// Whether the material of the leaf at `place` reaches the point `x`, which the leaf holds
    /// or which is as close to a face of it as [`Solution::descend`] takes for on it. A leaf
    /// wholly inside the part does. Of another, it is whether the part holds one of nine
    /// points of the leaf: the nearest to `x` among those [`NEAR`] of the leaf's size inside
    /// its faces, which tells the two sides of a plane apart, or one of the eight a further
    /// such step from that one along all three axes, each way, and no closer to the faces.
    /// The eight are for a point of the part's surface: the inside test puts a point of a face
    /// on the side it chooses, and at an edge or a corner of the part the material lies to one
    /// side along more than one axis. Every inside test is exact; the steps are what is
    /// chosen, and material thinner than a step is not found by them.
    fn reaches(&self, place: &Place, x: [f64; 3]) -> bool {
        if place.whole {
            return true;
        }
        let inset = NEAR * place.size;
        let within = |x: [f64; 3]| [0, 1, 2].map(|a| x[a].max(place.lo[a] + inset).min(place.lo[a] + place.size - inset));
        let inside = |x: [f64; 3]| self.solid.contains(x).unwrap_or(false);
        let nearest = within(x);
        inside(nearest) || (0..8).any(|corner| inside(within([0, 1, 2].map(|a| nearest[a] + if (corner >> a) & 1 == 1 { inset } else { -inset }))))
    }

    /// The element that holds `x`, its natural coordinates there and the size of its cell.
    ///
    /// A point within [`NEAR`] of the plane between two cells is held by both, and several
    /// cells hold a point on an edge or at a corner of theirs. It is read in the first of
    /// them whose material reaches it ([`Solution::reaches`]): a face of the part that lies in
    /// such a plane belongs to the cell its material is in, and the cell on its other side,
    /// which may hold other material, would continue a polynomial there that was fitted to
    /// that. Where the material of none reaches the point, the first cell that holds it is
    /// taken, and its polynomial continued. In a cell of several islands the element is that
    /// of the island the point is in ([`islands::island_at`]).
    fn locate(&self, x: [f64; 3]) -> Option<(usize, [f64; 3], f64)> {
        let candidates = [0, 1, 2].map(|a| self.grid.holding(a, x[a], NEAR));
        // The leaf to read the point in, and whether the first was asked for its material:
        // one leaf holds most points, and is taken as it is with no test.
        let (mut taken, mut asked): (Option<Place>, bool) = (None, false);
        let mut found = |place: Place| {
            let Some(first) = taken else {
                taken = Some(place);
                return false;
            };
            if !std::mem::replace(&mut asked, true) && self.reaches(&first, x) {
                return true;
            }
            let reaches = self.reaches(&place, x);
            if reaches {
                taken = Some(place);
            }
            reaches
        };
        'cells: for k in candidates[2].into_iter().flatten() {
            for j in candidates[1].into_iter().flatten() {
                for i in candidates[0].into_iter().flatten() {
                    let Some(&root) = self.tree.root.get(self.grid.index([i, j, k])) else { continue };
                    if root != NONE && self.descend(root as usize, x, &mut found) {
                        break 'cells;
                    }
                }
            }
        }
        let place = taken?;
        let island = u32::try_from(place.node)
            .ok()
            .and_then(|node| self.split.get(&node))
            .map_or(0, |(pieces, of_piece)| islands::island_at(pieces, of_piece, x));
        Some((place.first + island, place.xi, place.size))
    }

    /// The displacement and its gradient ∂uᵢ/∂xⱼ at `x`, from the polynomial of the cell that
    /// holds the point.
    fn field(&self, x: [f64; 3]) -> Option<([f64; 3], [[f64; 3]; 3])> {
        let (element, xi, size) = self.locate(x)?;
        Some(cell::field(&self.shapes, xi, size, &self.space.local(element, &self.u)))
    }

    /// The fraction of its volume that the cell that holds a point of the part holds in material
    /// (with refinement, the cell that is not divided): 1 for a cell wholly inside the part. In
    /// a cell that holds several pieces of material it is the fraction that the piece the point
    /// is in holds, which has a polynomial of its own.
    /// The polynomial of a cell that holds little is fitted to little, and its stress is the
    /// least accurate of the solution ([`Solution::stress`]): a caller that reports a peak can
    /// say how full the cell it was read in is.
    pub fn material_fraction(&self, x: [f64; 3]) -> Option<f64> {
        let (element, _, _) = self.locate(x)?;
        self.fractions.get(element).copied()
    }

    /// Whether the point is in the part's material, by the exact inside test of its surface; a
    /// point on the surface may be taken to be either side.
    pub fn holds(&self, x: [f64; 3]) -> bool {
        self.solid.contains(x).unwrap_or(false)
    }

    /// The size of the cell that holds a point of the part (with refinement, the cell that is
    /// not divided). The solution is one polynomial over that length, so its stress is read
    /// well at points this far apart over the degree.
    pub fn cell_size(&self, x: [f64; 3]) -> Option<f64> {
        self.locate(x).map(|(_, _, size)| size)
    }

    /// The displacement at a point of the part; `None` outside the cells that hold material
    /// (with refinement, the cells that are not divided). In the part of a cut cell outside the
    /// material it is the cell's polynomial continued. A point on the plane between two cells
    /// is read in the first of them whose material reaches it, and in the first that holds it
    /// where the material of neither does.
    pub fn displacement(&self, x: [f64; 3]) -> Option<[f64; 3]> {
        self.field(x).map(|(u, _)| u)
    }

    /// The stress at a point of the part, in the order xx, yy, zz, xy, xz, yz: the derivative of
    /// the polynomial of the cell that holds the point.
    ///
    /// The polynomial of a cut cell is fitted to the material the cell holds, so the stress in
    /// a cell that holds little is the least accurate ([`Solution::material_fraction`]). It is
    /// read as it is all the same: no other cell's polynomial is mixed into it.
    pub fn stress(&self, x: [f64; 3]) -> Option<[f64; 6]> {
        self.at(x).map(|(_, stress)| stress)
    }

    /// The displacement and the stress at a point of the part ([`Solution::displacement`],
    /// [`Solution::stress`]), read together: half the work of asking for each.
    pub fn at(&self, x: [f64; 3]) -> Option<([f64; 3], [f64; 6])> {
        let (u, g) = self.field(x)?;
        Some((u, self.stress_of(&g)))
    }

    /// The size of the cell that holds a point of the part with the displacement and the stress
    /// there ([`Solution::cell_size`], [`Solution::at`]), from one search for the cell.
    pub fn sample(&self, x: [f64; 3]) -> Option<(f64, [f64; 3], [f64; 6])> {
        let (element, xi, size) = self.locate(x)?;
        let (u, g) = cell::field(&self.shapes, xi, size, &self.space.local(element, &self.u));
        Some((size, u, self.stress_of(&g)))
    }

    /// The stress of the displacement gradient `g`, in the order xx, yy, zz, xy, xz, yz.
    fn stress_of(&self, g: &[[f64; 3]; 3]) -> [f64; 6] {
        let (lambda, mu) = (self.lame.lambda, self.lame.mu);
        let dilatation = lambda * (g[0][0] + g[1][1] + g[2][2]);
        [
            dilatation + 2.0 * mu * g[0][0],
            dilatation + 2.0 * mu * g[1][1],
            dilatation + 2.0 * mu * g[2][2],
            mu * (g[0][1] + g[1][0]),
            mu * (g[0][2] + g[2][0]),
            mu * (g[1][2] + g[2][1]),
        ]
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
    /// outside the part has a small stiffness; between solutions on other cells the cut cells
    /// are integrated anew, and the parameters of the weak supports differ). The numbers tell
    /// how much the last refinement still moved the result. They are an indicator, not a
    /// bound: a small change is necessary for a converged result and does not prove one, and a
    /// stress at a sharp re-entrant edge never settles. A ratio whose denominator is zero is
    /// zero when nothing changed and infinite otherwise.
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

/// What each face carries, and the body force per volume.
fn conditions(supports: &[Support], loads: &[Load], areas: &BTreeMap<u32, f64>, density: f64, held: bool) -> Result<(BTreeMap<u32, Face>, [f64; 3])> {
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
    if !held && !faces.values().any(Face::supported) {
        return Err(Error::Invalid("the part has no support: prescribe the displacement of at least one face".into()));
    }
    Ok((faces, body))
}

/// What makes a model smaller, for the message of a limit.
fn smaller(refine: usize) -> &'static str {
    if refine > 0 { "use a larger cell size, a lower degree or fewer levels of refinement" } else { "use a larger cell size or a lower degree" }
}

/// How the bodies of one system are solved, from what each asks for: they are one system,
/// solved one way, and bodies that ask for different ways are refused.
pub(crate) fn one_solver(mut asked: impl Iterator<Item = Solver>) -> Result<Solver> {
    let first = asked.next().unwrap_or(Solver::Auto);
    if asked.any(|solver| solver != first) {
        return Err(Error::Invalid("the parts of an assembly are one system and are solved one way: give them all the same solver".into()));
    }
    Ok(first)
}

/// What a factorization could not do, as an error of a solve; `refine` is in the wording of
/// a factor that is too large.
pub(crate) fn factor_error(e: FactorError, refine: usize) -> Error {
    match e {
        FactorError::NotPositiveDefinite { column } | FactorError::Singular { column } => Error::singular(&format!("equation {column}")),
        FactorError::TooLarge { entries, limit } => {
            Error::Limit(format!("the factorization needs {entries} entries; the limit is {limit} ({})", smaller(refine)))
        }
        FactorError::OutOfMemory { entries } => Error::Limit(format!("no memory for a factorization of {entries} entries")),
        FactorError::Internal(message) => Error::Internal(message),
        FactorError::Cancelled => Error::cancelled(),
    }
}

/// What an element contributes.
struct Integrated {
    /// Its stiffness and load on its functions; `None` for a cell wholly inside the part with
    /// its own modes, which has the matrices of its level ([`Whole`]).
    stiffness: Option<Vec<f64>>,
    load: Option<Vec<f64>>,
    cut: Option<Cut>,
}

/// What an element of a cut cell leaves behind.
struct Cut {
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

/// The stiffness and the body load of the cells of one level that are wholly inside the part,
/// on their own modes.
struct Whole {
    stiffness: Vec<f64>,
    load: Vec<f64>,
}

/// Which cells a test divides, in place of the surface's curvature: asked for every cell that
/// holds material with its level, its lowest corner and its size.
pub(crate) type Marker<'a> = &'a (dyn Fn(usize, [f64; 3], f64) -> bool + Sync);

/// Solve one linear static step of the part bounded by `surface` (closed, outward-oriented, in
/// SI units, its triangles tagged with their faces).
///
/// Fails with [`Error::Invalid`] on unusable input (which includes levels of refinement whose
/// finest cells the coordinates do not resolve), [`Error::Limit`] when the grid, the
/// system or its factorization would be too large, and [`Error::Singular`] when the supports do
/// not hold the part. Before it fails for size or for a singular system it falls back: on fewer
/// levels where gaps end ([`Options::gaps`]), on the pieces joined ([`Stats::joined`]), on a
/// larger fictitious stiffness ([`Stats::fictitious`]), and on the solution before a round
/// that is too large or cannot be solved ([`Stats::left_out`]).
pub fn solve(
    surface: &BoundarySurface,
    material: &Material,
    supports: &[Support],
    loads: &[Load],
    options: &Options,
    limits: &Limits,
) -> Result<Solution> {
    solve_rounds(surface, material, supports, loads, options, limits, false)
}

/// [`solve`]. A round takes the integrals of the cut cells it leaves as they are from the round
/// before: integrating a cut cell is the most work a cell takes, and a round leaves most cells
/// as they were. With `again` every round integrates them again, which must give the same bits
/// (the unit tests compare the two).
fn solve_rounds(
    surface: &BoundarySurface,
    material: &Material,
    supports: &[Support],
    loads: &[Load],
    options: &Options,
    limits: &Limits,
    again: bool,
) -> Result<Solution> {
    let mut next = Round { again, ..Round::default() };
    let (mut solution, used) = solve_marked(surface, material, supports, loads, options, limits, None, &next)?;
    // The rounds that follow the solution ([`Options::adapt`]): each divides the cells the last
    // solution is least resolved in and solves again, as the first solve was solved in the end
    // (with the levels where gaps end that fitted, with the pieces joined if they had to be).
    for round in 0..options.adapt.min(MAX_REFINE) {
        let before = next.asked.len();
        next.asked.extend(solution.least_resolved(options.share, used.finest()));
        if next.asked.len() == before {
            break;
        }
        next.before = Some((solution.stats.stiffness_entries, solution.stats.factor_entries));
        match solve_raising(surface, material, supports, loads, &used, limits, None, &next) {
            Ok(mut finer) => {
                finer.stats.rounds = round + 1;
                finer.stats.joined = solution.stats.joined;
                finer.stats.dropped_gap_levels = solution.stats.dropped_gap_levels;
                finer.stats.settled =
                    if finer.strain_energy != 0.0 { (finer.strain_energy - solution.strain_energy) / finer.strain_energy } else { 0.0 };
                let settled = finer.stats.settled.abs().sqrt() <= options.settle;
                solution = finer;
                if settled {
                    break;
                }
            }
            // Too large with this round's cells, or not to be solved with them: the solution
            // before it stands.
            Err(Error::Limit(_) | Error::Singular(_)) => {
                solution.stats.left_out = true;
                break;
            }
            Err(e) => return Err(e),
        }
    }
    Ok(solution)
}

/// The modes of the highest degree among `modes`, those of degree `p` in the tensor product or
/// the trunk space: the ones that degree p − 1 of the same basis lacks ([`highest`]). At degree
/// 1 there is no degree below the highest: every mode counts there, and the indicator of a
/// round is the cell's strain energy.
fn top_modes(modes: &[[u8; 3]], p: usize, trunk: bool) -> Vec<bool> {
    modes.iter().map(|mode| p == 1 || highest(*mode, p, trunk)).collect()
}

/// The strain energy ½ uᵀ K u of an element with the stiffness `k` and the unknowns `local`,
/// and of what the functions of its modes marked in `top` alone carry ([`Options::adapt`]), or
/// the whole energy where that is less: both bound what the lower degrees leave of the solution
/// in the cell (dropping the highest, or dropping all), and in a sliver of material the highest
/// and the lower ones carry large parts that cancel.
fn element_energies(k: &[f64], local: &[f64], top: &[bool]) -> (f64, f64) {
    let n = local.len().max(1);
    let mut energy = 0.0;
    for (row, x) in k.chunks_exact(n).zip(local) {
        energy += x * row.iter().zip(local).map(|(a, b)| a * b).sum::<f64>();
    }
    let in_top = |unknown: usize| top.get(unknown / 3).copied().unwrap_or(false);
    let mut surplus = 0.0;
    for (r, (row, x)) in k.chunks_exact(n).zip(local).enumerate() {
        if in_top(r) {
            surplus += x * row.iter().zip(local).enumerate().filter(|(c, _)| in_top(*c)).map(|(_, (a, b))| a * b).sum::<f64>();
        }
    }
    (0.5 * energy, 0.5 * surplus.min(energy.max(0.0)))
}

/// What a solve of [`solve`] takes from the solves before it ([`Options::adapt`]).
#[derive(Default)]
pub(crate) struct Round {
    /// The cells to divide besides those the surface's curvature names, by level and place.
    asked: BTreeSet<(u8, [u32; 3])>,
    /// The entries of the stiffness and of its factor in the solve before, when there was one.
    before: Option<(usize, usize)>,
    /// The cut cells of the solve before that were not divided, by level and place, each with
    /// its integrals; and what those depend on besides the cell: the level the surface was
    /// moved onto the planes of, and whether the pieces of material were told apart
    /// ([`Options::separate`]). A solve that differs in either integrates its cells itself.
    cuts: RefCell<((usize, bool), BTreeMap<(u8, [u32; 3]), Arc<CutLeaf>>)>,
    /// Whether the last solve, when it stopped at a limit, had by then added cells where gaps
    /// end ([`Options::gaps`]), and did not stop for a cell that was there without them: what
    /// [`solve_marked`] solves again with a level less for.
    at_gaps: Cell<bool>,
    /// Whether the cut cells are integrated again whatever the solve before left
    /// ([`solve_rounds`]).
    again: bool,
    /// What the separate pieces of all cut cells may keep, where that is less than
    /// [`ISLAND_NUMBERS`]: what the bodies of an assembly before this one left of it
    /// ([`Round::hold_islands_to`]), or what a unit test holds a solve to.
    island_numbers: Option<usize>,
}

impl Round {
    /// Hold what the separate pieces of this solve's cut cells may keep to `room`.
    pub(crate) fn hold_islands_to(&mut self, room: usize) {
        self.island_numbers = Some(room);
    }
}

/// What the separate pieces of a cut cell keep beyond its first: `numbers` for each
/// ([`ISLAND_NUMBERS`]).
fn kept_beyond(leaf: &CutLeaf, numbers: usize) -> usize {
    leaf.inside.len().saturating_sub(1).saturating_mul(numbers)
}

/// How many of the cut cells that are left are integrated next: as many as fit in `room`
/// together if each kept what it `could`, and one at least while any are left. A first cell
/// that could keep more than the room is a run alone: nothing is integrated with it before
/// what it does keep is counted. The cells are taken in their order, so the runs are the same
/// whatever the threads.
fn run_of(could: impl Iterator<Item = usize>, mut room: usize) -> usize {
    let mut count = 0;
    for numbers in could {
        if numbers > room {
            return count.max(1);
        }
        room -= numbers;
        count += 1;
    }
    count
}

/// One solve of [`solve`] with exactly these options: dividing the cells `marker` names (up to
/// [`Options::refine`] levels) when there is one, and the cells `round` asks for besides. The
/// fictitious stiffness is as small as the factorization allows ([`Options::fictitious`]): the
/// fraction asked for, then a hundred times more at a time, and no less than the default, up to
/// the one that keeps the margin for this material.
#[allow(clippy::too_many_arguments)]
fn solve_raising(
    surface: &BoundarySurface,
    material: &Material,
    supports: &[Support],
    loads: &[Load],
    options: &Options,
    limits: &Limits,
    marker: Option<Marker>,
    round: &Round,
) -> Result<Solution> {
    let lame = material.lame()?;
    options.check()?;
    let most = most_fictitious(&lame);
    let mut fictitious = options.fictitious;
    // Each step multiplies the fraction and the default is at most four steps from the largest,
    // so the loop ends after at most six solves.
    loop {
        match solve_at(surface, material, &lame, supports, loads, options, limits, fictitious, marker, round) {
            Err(Error::Singular(_)) if fictitious < most => fictitious = raised(fictitious, most),
            result => return result,
        }
    }
}

/// The first solve of [`solve`], with what it falls back on when the step cannot be solved as
/// asked, and the options it was solved with in the end.
#[allow(clippy::too_many_arguments)]
fn solve_marked(
    surface: &BoundarySurface,
    material: &Material,
    supports: &[Support],
    loads: &[Load],
    options: &Options,
    limits: &Limits,
    marker: Option<Marker>,
    round: &Round,
) -> Result<(Solution, Options)> {
    let attempt = |options: &Options| solve_raising(surface, material, supports, loads, options, limits, marker, round);
    // The cells divided where gaps end may make the system too large ([`Options::gaps`]): then
    // with a level less of them, down to none. A limit reached without such a cell is not
    // theirs, and fewer levels would not lift it.
    let mut fewer = *options;
    let first = loop {
        match attempt(&fewer) {
            Err(Error::Limit(_)) if fewer.separate && fewer.gaps > 0 && round.at_gaps.get() => fewer.gaps -= 1,
            result => break result,
        }
    };
    let first = first.map(|mut solution| {
        solution.stats.dropped_gap_levels = options.gaps - fewer.gaps;
        solution
    });
    match first {
        // Told apart, a piece of material may be held by nothing ([`Options::separate`]): the
        // step with the pieces joined, when that one can be solved.
        Err(Error::Singular(message)) if options.separate => {
            let joined = Options { separate: false, ..*options };
            match attempt(&joined) {
                Ok(mut solution) => {
                    solution.stats.joined = true;
                    Ok((solution, joined))
                }
                Err(Error::Singular(_)) => Err(Error::Singular(message)),
                Err(other) => Err(other),
            }
        }
        result => result.map(|solution| (solution, fewer)),
    }
}

/// How much the fictitious stiffness is raised at a time when the system is singular to working
/// precision: the two decades of margin [`Options::FICTITIOUS`] has over the pivot tolerance.
const FICTITIOUS_STEP: f64 = 100.0;

/// The largest fictitious stiffness that keeps the margin for a material.
pub(crate) fn most_fictitious(lame: &Lame) -> f64 {
    margin_fraction(lame).min(1.0)
}

/// The fictitious stiffness that is tried after `fictitious` when the system is singular to
/// working precision: a step more, no less than the default and no more than `most`.
pub(crate) fn raised(fictitious: f64, most: f64) -> f64 {
    (fictitious * FICTITIOUS_STEP).max(Options::FICTITIOUS).min(most)
}

/// Divide the cells of `tree` that are too coarse, level by level up to `levels`
/// ([`Options::refine`]): the cut cells across which the surface turns by more than `turn` and
/// the cells around them, or the cells `marker` names; and, to any level up to [`MAX_REFINE`],
/// the cells `asked` for by level and place ([`Options::adapt`]), without the cells around
/// them. `touching` and
/// `pieces` hold the surface in every cell of the tree ([`grid::Sorted`]) and get those of the
/// new cells, which are sorted by the exact decisions the cells of the grid are sorted by
/// ([`grid::sort_into_box`]). `curvature` is that of the surface at its triangles
/// ([`grid::curvatures`]), read where the levels divide by it.
#[allow(clippy::too_many_arguments)]
fn divide_cells(
    grid: &Grid,
    tree: &mut Tree,
    surface: &Triangles,
    solid: &Solid,
    touching: &mut Vec<Vec<u32>>,
    pieces: &mut Vec<Vec<Piece>>,
    levels: usize,
    turn: f64,
    curvature: &[f64],
    marker: Option<Marker>,
    asked: &BTreeSet<(u8, [u32; 3])>,
) -> Result<()> {
    let base = tree.nodes.len();
    // The cells of the level being looked at: the ones the level before made.
    let mut first = 0;
    let deepest_asked = asked.iter().map(|(level, _)| usize::from(*level) + 1).max().unwrap_or(0);
    for level in 0..levels.max(deepest_asked).min(MAX_REFINE) {
        let end = tree.nodes.len();
        let size = grid.step(level);
        let leaf = |node: usize| tree.nodes.get(node).filter(|cell| cell.is_leaf() && cell.material());
        let marked: Vec<bool> = (first..end)
            .map(|node| {
                let Some(cell) = leaf(node) else { return false };
                match marker {
                    Some(marker) => marker(level, grid.fine_lo(level, cell.position()), size),
                    None => level < levels && cell.kind == Kind::Cut && turns(curvature, turn, size, pieces.get(node)),
                }
            })
            .collect();
        let is_marked = |node: usize| node >= first && marked.get(node - first).copied().unwrap_or(false);
        let divided: Vec<usize> = (first..end)
            .filter(|&node| {
                let Some(cell) = leaf(node) else { return false };
                if is_marked(node) || asked.contains(&(cell.level, cell.ijk)) {
                    return true;
                }
                if marker.is_some() {
                    return false;
                }
                // The cells across the faces of a marked one are divided with it.
                let at = cell.ijk.map(i64::from);
                (0..3).any(|axis| {
                    [-1, 1].into_iter().any(|step| {
                        let mut beside = at;
                        beside[axis] += step;
                        tree.find(level, beside).is_some_and(is_marked)
                    })
                })
            })
            .collect();
        if divided.is_empty() {
            break;
        }
        if end - base + 8 * divided.len() > MAX_CELLS {
            return Err(Error::Limit(format!(
                "refinement would make more than {MAX_CELLS} cells (use fewer levels of refinement or a larger cell size)"
            )));
        }
        divide_nodes(grid, tree, surface, solid, touching, pieces, &divided)?;
        first = end;
    }
    Ok(())
}

/// The size of the smallest cells `refine` divides a grid of `options` into for `surface`: a cut
/// cell is divided while a facet it holds turns more than the limit across it ([`turns`]), so
/// the cells are halved while the most curved facet does, for `refine` levels at most. A flat
/// face and a sharp edge divide none. The surface is read as the solve reads it, on the planes
/// of the finest cells ([`on_grid`]); the levels `adapt` and the ends of gaps add (by the
/// solution and by the cells) are not counted. The solve divides no cell finer than this for
/// the surface's curvature, and divides down to it where a cut cell holds the most curved
/// facet: a facet's curvature is that of an edge, which the facet across it shares, and one
/// of the two passes through the inside of a cell, so through a cut one, unless both lie on
/// planes of the grid. Refused as the solve refuses a surface it cannot put on that grid.
pub fn finest_cell(surface: &BoundarySurface, options: &Options) -> Result<f64> {
    let (_, corners) = on_grid(surface, options)?;
    let normals = unit_normals(&corners);
    let feature = grid::feature_flags(surface);
    let curvature = grid::curvatures(&Triangles { corners: &corners, normals: &normals, across: surface.neighbors(), feature: &feature });
    let most = curvature.iter().copied().filter(|k| k.is_finite()).fold(0.0, f64::max);
    let mut size = options.cell_size;
    for _ in 0..options.refine.min(MAX_REFINE) {
        if size * most > options.turn_limit() * (1.0 + AT_LIMIT) {
            size /= 2.0;
        } else {
            break;
        }
    }
    Ok(size)
}

/// The surface on the grid of `options`: the grid over the surface's box, and its triangles
/// with their corners on the planes of the finest cells the options allow, where a corner is
/// within [`grid::SNAP`] of the size of those cells from one. A face of the part that lies on
/// one lies on it exactly, so the surface that is solved depends on those options, by that
/// little. The finest cells there can be are divided for the surface's curvature, then by the
/// rounds that follow the solution (each a level at most), then where gaps end: the same in
/// every round, so a cell is the same cell in each.
fn on_grid(surface: &BoundarySurface, options: &Options) -> Result<(Grid, Vec<[[f64; 3]; 3]>)> {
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
    let finest = options.finest();
    if !grid.resolves(finest) {
        return Err(Error::Invalid(format!(
            "cells of {}, the finest the levels of refinement ask for, are below the resolution of the coordinates (use fewer levels or a larger cell size)",
            grid.step(finest)
        )));
    }
    let mut triangles = Vec::with_capacity(surface.triangles().len());
    for t in surface.triangles() {
        let corner = |v: u32| {
            vertices
                .get(v as usize)
                .map(|x| grid.snap_to(*x, finest))
                .ok_or_else(|| Error::Internal("a surface triangle names a missing vertex".into()))
        };
        triangles.push([corner(t[0])?, corner(t[1])?, corner(t[2])?]);
    }
    Ok((grid, triangles))
}

/// The outward unit normal of each triangle; none (zero) for one without area.
fn unit_normals(triangles: &[[[f64; 3]; 3]]) -> Vec<[f64; 3]> {
    triangles
        .iter()
        .map(|t| {
            let normal = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let length = dot(normal, normal).sqrt();
            if length > 0.0 { [normal[0] / length, normal[1] / length, normal[2] / length] } else { [0.0; 3] }
        })
        .collect()
}

/// Whether the surface turns across a cell of `size` that owns the pieces `owned` by more than
/// `turn`, by the curvature at its triangles ([`grid::curvatures`]).
fn turns(curvature: &[f64], turn: f64, size: f64, owned: Option<&Vec<Piece>>) -> bool {
    let curved = |piece: &Piece| curvature.get(piece.triangle as usize).copied().unwrap_or(0.0);
    size * owned.map_or(0.0, |owned| owned.iter().map(curved).fold(0.0, f64::max)) > turn * (1.0 + AT_LIMIT)
}

/// Divide the leaves `divided` of `tree` into eight each, sorting the surface each holds
/// (`touching`, `pieces`) into the new cells by the exact decisions the cells of the grid are
/// sorted by ([`grid::sort_into_box`]).
fn divide_nodes(
    grid: &Grid,
    tree: &mut Tree,
    surface: &Triangles,
    solid: &Solid,
    touching: &mut Vec<Vec<u32>>,
    pieces: &mut Vec<Vec<Piece>>,
    divided: &[usize],
) -> Result<()> {
    let children = fieldcraft_parallel::map(divided.len(), |i| -> Result<Vec<(Kind, Vec<u32>, Vec<Piece>)>> {
        let broken = || Error::Internal("a cell to divide is missing".into());
        let node = *divided.get(i).ok_or_else(broken)?;
        let cell = tree.nodes.get(node).ok_or_else(broken)?;
        let reach = touching.get(node).ok_or_else(broken)?;
        let (level, at) = (usize::from(cell.level), cell.position());
        (0..8usize)
            .map(|child| {
                let at = [2 * at[0] + (child & 1), 2 * at[1] + ((child >> 1) & 1), 2 * at[2] + ((child >> 2) & 1)];
                let (lo, hi) = (grid.fine_lo(level + 1, at), grid.fine_hi(level + 1, at));
                let found = grid::sort_into_box(surface.corners, reach, lo, hi)?;
                // A cell the surface cuts is cut; a part of a cell wholly inside is inside; any
                // other lies on one side of the surface, which its centre decides.
                let kind = if found.cut {
                    Kind::Cut
                } else if cell.kind == Kind::Inside || solid.contains([0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])])? {
                    Kind::Inside
                } else {
                    Kind::Outside
                };
                Ok((kind, found.touching, found.pieces))
            })
            .collect()
    });
    for (node, children) in divided.iter().zip(children) {
        let children = children?;
        let mut kinds = [Kind::Outside; 8];
        for (kind, child) in kinds.iter_mut().zip(&children) {
            *kind = child.0;
        }
        if children.len() != kinds.len() {
            return Err(Error::Internal("a divided cell has not eight children".into()));
        }
        tree.divide(*node, kinds)?;
        for (_, reach, owned) in children {
            touching.push(reach);
            pieces.push(owned);
        }
        // The surface in a divided cell is its children's.
        if let Some(list) = touching.get_mut(*node) {
            *list = Vec::new();
        }
        if let Some(list) = pieces.get_mut(*node) {
            *list = Vec::new();
        }
    }
    Ok(())
}

/// [`solve`] with the fictitious stiffness `fictitious` in place of the options', for options
/// that are checked and the material's Lamé constants `lame`. In three steps: the body on its
/// grid ([`prepare`]), the system of its cells ([`system`]), and what is read from the solution
/// ([`Body::finish`]).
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
    marker: Option<Marker>,
    round: &Round,
) -> Result<Solution> {
    let mut body = prepare(surface, material, lame, supports, loads, options, limits, fictitious, marker, round, None)?;
    let solved = system(std::slice::from_mut(&mut body), &Joints::default(), round.before, limits)?;
    body.finish(solved.into_iter().next().ok_or_else(missing)?)
}

/// One body on its grid, with all that its system is added up from and its solution read with:
/// its cells, sorted and divided, the integrals of the cut ones, and its unknowns.
pub(crate) struct Body {
    options: Options,
    lame: Lame,
    fictitious: f64,
    grid: Grid,
    shapes: Shapes,
    /// The outward unit normal and the face of each surface triangle, and what the faces carry.
    normals: Vec<[f64; 3]>,
    tags: Vec<u32>,
    faces: BTreeMap<u32, Face>,
    /// The largest coordinate of the surface as it is solved, whatever its sign.
    reach: f64,
    /// The body force, per volume.
    force: [f64; 3],
    solid: Solid,
    tree: Tree,
    /// The pieces of surface each cell of the tree owns, and the integrals of its cut leaves.
    pieces: Vec<Vec<Piece>>,
    cuts: Vec<Option<Arc<CutLeaf>>>,
    space: Space,
    /// The matrices of the cells of each level that the surface does not cut.
    wholes: Vec<Whole>,
    /// The rule of the reactions, and that of a supported or loaded piece of surface.
    surface_rule: Vec<(f64, f64)>,
    piece_rule: Vec<(f64, f64)>,
    /// What is known of the solve before its system is added up.
    stats: Stats,
}

/// The solution of a body in a [`system`], with what its cells left behind as they were added
/// up.
pub(crate) struct Solved {
    /// Three displacement coefficients per mode.
    u: Vec<f64>,
    /// Of each element: its Nitsche parameter, and the fraction of its cell that its material
    /// holds.
    nitsche: Vec<f64>,
    fractions: Vec<f64>,
    stats: Stats,
}

fn too_many(unknowns: usize, limits: &Limits, refine: usize) -> Error {
    Error::Limit(format!("{unknowns} unknowns; the limit is {} ({})", limits.max_dofs, smaller(refine)))
}

fn too_large(entries: usize, refine: usize) -> Error {
    Error::Limit(format!("the stiffness would have {entries} entries or more; the limit is {MAX_MATRIX_ENTRIES} ({})", smaller(refine)))
}

/// The load of a body force on the unknowns of a cell, from the integrals of its shape
/// functions.
fn body_load(force: &[f64; 3], shape_integrals: &[f64]) -> Vec<f64> {
    (0..3 * shape_integrals.len()).map(|row| force[row % 3] * shape_integrals.get(row / 3).copied().unwrap_or(0.0)).collect()
}

/// The first step of [`solve_at`]: the surface on the grid, the cells sorted and divided, the
/// cut ones integrated, and the unknowns numbered as the cells find them. One body alone has
/// no `bonded`. A body of an assembly ([`crate::bonds`]) has the faces of it that bonds name,
/// and needs no support of its own: its caller has seen to what holds it.
#[allow(clippy::too_many_arguments)]
pub(crate) fn prepare(
    surface: &BoundarySurface,
    material: &Material,
    lame: &Lame,
    supports: &[Support],
    loads: &[Load],
    options: &Options,
    limits: &Limits,
    fictitious: f64,
    marker: Option<Marker>,
    round: &Round,
    bonded: Option<&BTreeSet<u32>>,
) -> Result<Body> {
    let asked = &round.asked;
    let at_gaps = &round.at_gaps;
    at_gaps.set(false);
    let lame = *lame;
    let p = options.degree;
    let trunk = options.basis == Basis::Trunk;
    let shapes = Shapes::new(p, local_modes(p, trunk)).ok_or_else(|| Error::Internal("the cell's modes lack a vertex mode".into()))?;
    let m = shapes.len();

    let (grid, triangles) = on_grid(surface, options)?;
    let finest = options.finest();
    let reach = triangles.iter().flatten().flatten().fold(0.0f64, |most, x| most.max(x.abs()));
    let tags: Vec<u32> = (0..triangles.len()).map(|t| surface.tri_face().get(t).copied().unwrap_or(0)).collect();
    let normals = unit_normals(&triangles);
    let mut areas: BTreeMap<u32, f64> = BTreeMap::new();
    for (t, tag) in triangles.iter().zip(&tags) {
        let normal = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        *areas.entry(*tag).or_insert(0.0) += 0.5 * dot(normal, normal).sqrt();
    }
    let (faces, force) = conditions(supports, loads, &areas, material.density, bonded.is_some())?;
    let on_surface = Surface { normals: &normals, tags: &tags, faces: &faces };
    let feature = grid::feature_flags(surface);
    let on_grid = Triangles { corners: &triangles, normals: &normals, across: surface.neighbors(), feature: &feature };

    // The cells: cut where they own a piece of the surface, else by their centre. The inside
    // test reads the triangles the grid sorts and the cells integrate, moved onto the planes of
    // the finest cells they are close to: one geometry for every decision.
    let solid = Solid::new(&triangles)?;
    let mut sorted = grid::sort_surface(&grid, &triangles)?;
    // What a face carries is integrated over its pieces, so a triangle no cell owns
    // ([`grid::Sorted::unowned`]) would drop its share of a support or a load without a word.
    // (Two sides of the part moved onto one plane inside the grid are both owned, by the cells
    // on either side: such a wall has no volume, and what it carries goes to those cells.)
    if let Some(face) = sorted.unowned.iter().filter_map(|t| tags.get(*t as usize)).find(|tag| faces.contains_key(tag)) {
        return Err(Error::Invalid(format!(
            "a part of face {face}, which carries a support or a load, is held by no cell: the surface is oriented inward there, or the part is thinner there than the cells tell apart (use a smaller cell size)"
        )));
    }
    // Nor would a bond find it: where two faces touch is found from the pieces the cells own.
    if let Some(face) = sorted.unowned.iter().filter_map(|t| tags.get(*t as usize)).find(|tag| bonded.is_some_and(|bonded| bonded.contains(tag))) {
        return Err(Error::Invalid(format!(
            "a part of face {face}, which a bond names, is held by no cell: the surface is oriented inward there, or the part is thinner there than the cells tell apart (use a smaller cell size)"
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
    // modes of three unknowns, and their stiffness at least 9 · active · m² / 8 entries. Dividing
    // cells adds functions and takes none away (the spaces are nested), so the bounds hold for
    // the refined cells as well; what the division adds is counted below, once it is made.
    let active = kinds.iter().filter(|kind| **kind != Kind::Outside).count();
    let at_least = active.saturating_mul(m) / 8;
    if at_least.saturating_mul(3) > limits.max_dofs {
        return Err(too_many(at_least.saturating_mul(3), limits, options.refine));
    }
    if active.saturating_mul(m * m) / 8 > MAX_MATRIX_ENTRIES / 9 {
        return Err(too_large((active.saturating_mul(m * m) / 8).saturating_mul(9), options.refine));
    }

    // The cells that hold material, divided where they are too coarse, each with the surface
    // in it.
    let mut tree = Tree::new(&grid, &kinds);
    let (mut touching, mut pieces): (Vec<Vec<u32>>, Vec<Vec<Piece>>) = (Vec::with_capacity(tree.nodes.len()), Vec::with_capacity(tree.nodes.len()));
    for (cell, root) in tree.root.iter().enumerate() {
        if *root != NONE {
            touching.push(sorted.touching.get_mut(cell).map(std::mem::take).unwrap_or_default());
            pieces.push(sorted.pieces.get_mut(cell).map(std::mem::take).unwrap_or_default());
        }
    }
    drop(sorted);
    drop(kinds);
    // The curvature of the surface at its triangles, where cells are divided by it.
    let curvature = if marker.is_none() && options.refine > 0 { grid::curvatures(&on_grid) } else { Vec::new() };
    let divides = options.refine > 0 || !asked.is_empty();
    if divides {
        divide_cells(
            &grid,
            &mut tree,
            &on_grid,
            &solid,
            &mut touching,
            &mut pieces,
            options.refine,
            options.turn_limit(),
            &curvature,
            marker,
            asked,
        )?;
    }
    // The limit again, before any of the cells the division made is integrated: their
    // functions are counted, as far as the limit. Telling pieces of material apart adds
    // unknowns to these and takes none away ([`Space::count`]). Counted as well before cells
    // are added where gaps end, so that a step that is too large without those is refused
    // as it is and not solved again with fewer of them ([`solve_marked`]).
    // (Every function is a mode of a cell of some level: where the cells times the modes of
    // one are within the limit, there is nothing to count.)
    let most = limits.max_dofs / 3;
    if (divides || (options.separate && options.gaps > 0)) && tree.nodes.len().saturating_mul(m) > most {
        let functions = Space::count(&tree, &shapes.modes, most);
        if functions > most {
            return Err(Error::Limit(format!(
                "{} unknowns or more; the limit is {} ({})",
                functions.saturating_mul(3),
                limits.max_dofs,
                smaller(options.refine)
            )));
        }
    }

    // The cut cells: their quadrature, and the separate pieces of material each holds. Where
    // a gap between such pieces ends, the cells are divided and the new ones integrated
    // ([`Options::gaps`]), round by round.
    let rule = gauss_legendre(p + 1);
    // 2p + 1 points: the second of a cut cell's three rules, and the rule of the reactions.
    let surface_rule = gauss_legendre(2 * p + 1);
    let third_rule = gauss_legendre(3 * p + 2);
    // The rule of a supported or loaded piece of surface, exact on an inclined one.
    let piece_rule = cell::piece_rule(p);
    let mut cuts: Vec<Option<Arc<CutLeaf>>> = Vec::new();
    // The cut cells of the solve before, when they were integrated as this one's are: on the
    // same surface, told apart or not as here.
    let before = round.cuts.take();
    let reused = (!round.again && before.0 == (finest, options.separate)).then_some(&before.1);
    let mut links: Vec<[u32; 4]> = Vec::new();
    // What the ends of gaps may cost: as many cells again as hold material, or [`GAP_CELLS`]
    // where that is more.
    let allowed = tree.nodes.iter().filter(|cell| cell.is_leaf() && cell.material()).count().max(GAP_CELLS);
    let (mut added, mut holding, mut unmeasured) = (0usize, 0usize, 0usize);
    // The cells from here on are the ones the ends of gaps add.
    let without_gaps = tree.nodes.len();
    // A round divides the cells that hold a gap's sides together, the largest first, so cells
    // that are already small beside larger ones take a round more for every level between
    // them: as many rounds as the levels asked for and the levels there are.
    let rounds = if options.gaps == 0 { 0 } else { (options.gaps + tree.deepest()).min(2 * MAX_REFINE) };
    let island_room = round.island_numbers.unwrap_or(ISLAND_NUMBERS);
    for round in 0..=rounds {
        cuts.resize(tree.nodes.len(), None);
        let mut todo = Vec::new();
        for (node, cell) in tree.nodes.iter().enumerate() {
            let Some(slot) = cuts.get_mut(node).filter(|slot| slot.is_none() && cell.is_leaf() && cell.kind == Kind::Cut) else { continue };
            match reused.and_then(|cells| cells.get(&(cell.level, cell.ijk))) {
                Some(leaf) => *slot = Some(Arc::clone(leaf)),
                None => todo.push(node),
            }
        }
        // The sheets of surface in each of those cells, where the pieces of material are told
        // apart: found once for a cell, for both of its integrations.
        let broken = || Error::Internal("a cut cell is missing".into());
        let place = |index: usize| {
            let node = *todo.get(index)?;
            let cell = tree.nodes.get(node)?;
            let level = usize::from(cell.level);
            Some((node, level, grid.fine_lo(level, cell.position()), grid.fine_hi(level, cell.position())))
        };
        let pieces_of = |node: usize| pieces.get(node).map(Vec::as_slice).unwrap_or_default();
        let sheets: Vec<Sheets> = match options.separate {
            true => fieldcraft_parallel::map(todo.len(), |index| {
                let (node, _, lo, hi) = place(index).ok_or_else(broken)?;
                islands::sheets(lo, hi, pieces_of(node), &on_grid, shapes.tables.k)
            })
            .into_iter()
            .collect::<Result<_>>()?,
            false => Vec::new(),
        };
        let integrate = |index: usize| -> Result<CutLeaf> {
            let (node, level, lo, hi) = place(index).ok_or_else(broken)?;
            let rules = [&rule[..], &surface_rule[..], &third_rule[..]];
            islands::integrate(
                &shapes.tables,
                lo,
                hi,
                grid.step(level),
                touching.get(node).map(Vec::as_slice).unwrap_or_default(),
                pieces_of(node),
                &on_grid,
                &solid,
                rules,
                // The octree is as much shallower as the cell is smaller.
                options.depth.saturating_sub(level),
                MAX_CELL_POINTS,
                sheets.get(index),
            )
        };
        // What the pieces beyond a cell's first keep, in all cut cells together, is held to
        // [`ISLAND_NUMBERS`]. How many pieces a cell holds is known once it is integrated, so
        // the cells are integrated in runs: each of as many cells as fit in what is left if
        // every one of them kept the most its sheets allow ([`Sheets::beyond`]), and one at
        // least; what they do keep is counted after each run, and with the cells taken from
        // the solve before. A cell of one sheet keeps none, and so does every cell where the
        // pieces are not told apart: such cells are one run, and so are those of most parts.
        let numbers = shapes.tables.k.saturating_pow(3);
        let beyond = |leaf: &CutLeaf| kept_beyond(leaf, numbers);
        let could = |index: usize| sheets.get(index).map_or(0, |sheets| sheets.beyond().saturating_mul(numbers));
        let mut kept = cuts.iter().flatten().fold(0usize, |sum, leaf| sum.saturating_add(beyond(leaf)));
        let mut done = 0;
        loop {
            if kept > island_room {
                return Err(Error::Limit(format!(
                    "the separate pieces of material in the cells would keep {kept} numbers or more; there is room for {island_room} ({})",
                    smaller(options.refine)
                )));
            }
            let run = run_of((done..todo.len()).map(could), island_room.saturating_sub(kept));
            if run == 0 {
                break;
            }
            let integrated = fieldcraft_parallel::map(run, |index| integrate(done + index));
            for (node, leaf) in todo.iter().skip(done).zip(integrated) {
                let leaf = leaf?;
                kept = kept.saturating_add(beyond(&leaf));
                if let Some(slot) = cuts.get_mut(*node) {
                    *slot = Some(Arc::new(leaf));
                }
            }
            done += run;
        }
        if !options.separate {
            break;
        }
        let held = |node: usize| -> Option<Held> {
            let cell = tree.nodes.get(node)?;
            let level = usize::from(cell.level);
            Some(Held {
                lo: grid.fine_lo(level, cell.position()),
                hi: grid.fine_hi(level, cell.position()),
                touching: touching.get(node).map(Vec::as_slice).unwrap_or_default(),
                pieces: pieces.get(node).map(Vec::as_slice).unwrap_or_default(),
                of_piece: cuts.get(node).and_then(|slot| slot.as_deref()).map(|leaf| leaf.of_piece.as_slice()).unwrap_or_default(),
            })
        };
        links = islands::links(&tree, &solid, &on_grid, &held, islands::MOST_FACE_LOOKS)?;
        // A gap wider than half a cell of the grid is none that a cell is divided for: the
        // largest cell is more than [`Options::GAP`] widths across only of a narrower one.
        const _: () = assert!(Options::GAP >= 2.0);
        let (sides, stopped) = islands::sides(&tree, &links, &held, on_grid.normals, 0.5 * grid.spacing, islands::MOST_LOOKS);
        unmeasured = stopped;
        let islands_of = |node: u32| cuts.get(node as usize).and_then(|slot| slot.as_deref()).map_or(1, CutLeaf::islands);
        // The cells that hold a gap's sides together over more than `gap` widths of it, of the
        // levels below `below`.
        let holders = |gap: f64, below: usize| crate::space::holding(&tree, &islands_of, &links, &sides, gap, &|level| grid.step(level), below);
        // No cell is divided past the level whose planes the surface was moved onto.
        // The last round divides nothing.
        let divided = if round == rounds { Vec::new() } else { holders(Options::GAP, finest) };
        // Each divided cell is seven cells more at most. Past the levels allowed, or past what
        // the ends of gaps may cost, the cells that are left hold their gaps' sides together:
        // the ones that do so over more than twice the widths asked for are counted, of every
        // level.
        let more = 7 * divided.len();
        if divided.is_empty() || added + more > allowed || tree.nodes.len() + 8 * divided.len() > 2 * MAX_CELLS {
            holding = holders(2.0 * Options::GAP, usize::MAX).len();
            break;
        }
        added += more;
        at_gaps.set(true);
        divide_nodes(&grid, &mut tree, &on_grid, &solid, &mut touching, &mut pieces, &divided)?;
        for node in divided {
            if let Some(slot) = cuts.get_mut(node) {
                *slot = None;
            }
        }
    }
    cuts.resize(tree.nodes.len(), None);
    drop(before);
    // A support or a load acts on the island its piece of surface bounds. Where the piece has
    // none of its own ([`CutLeaf::unplaced`]) it would act on material it may not touch, so
    // the step is refused; a free piece of surface adds nothing to the matrices and the loads,
    // whichever island it is put with, and is counted ([`Stats::unplaced_pieces`]). So in a
    // cell of one island: the piece bounds none of its material. The cells are what cannot
    // tell, so it is a limit: a round that runs into it is left out, and a level less at the
    // gaps is tried when the cell is one the ends of gaps added.
    let mut unplaced_pieces = 0usize;
    for (node, leaf) in cuts.iter().enumerate() {
        let Some(leaf) = leaf.as_deref().filter(|leaf| !leaf.unplaced.is_empty()) else { continue };
        unplaced_pieces += leaf.unplaced.len();
        let owned = pieces.get(node).map(Vec::as_slice).unwrap_or_default();
        if let Some(face) = leaf.unplaced.iter().filter_map(|index| owned.get(*index as usize)).find_map(|piece| on_surface.carrying(piece)) {
            at_gaps.set(node >= without_gaps);
            return Err(Error::Limit(format!(
                "face {face} is supported or loaded on a piece of surface that bounds no material its cell can tell \
                 (use another cell size, or move the grid with the offset)"
            )));
        }
    }
    // The cut cells the levels at curved faces ran out on, among the cells as they are solved.
    let still_turns = |(node, cell): &(usize, &Node)| {
        cell.is_leaf() && cell.kind == Kind::Cut && turns(&curvature, options.turn_limit(), grid.step(usize::from(cell.level)), pieces.get(*node))
    };
    let turning_cells = if curvature.is_empty() { 0 } else { tree.nodes.iter().enumerate().filter(still_turns).count() };
    // For the solve after this one: the next round, or this one again with more fictitious
    // stiffness.
    let kept = (tree.nodes.iter().zip(&cuts)).filter_map(|(cell, leaf)| Some(((cell.level, cell.ijk), Arc::clone(leaf.as_ref()?)))).collect();
    round.cuts.replace(((finest, options.separate), kept));
    let cut_of = |node: usize| cuts.get(node).and_then(|slot| slot.as_deref());

    // The unknowns: every island of a cell an element, and the functions told apart that
    // material does not join.
    let space = Space::with_islands(
        &tree,
        &shapes.modes,
        p,
        &|node| cut_of(node as usize).map_or(1, CutLeaf::islands),
        options.separate.then_some(&links[..]),
    );
    let separated = space.told_apart;
    if space.elements.is_empty() {
        return Err(Error::Invalid("no cell holds material: the surface must be closed and oriented outward".into()));
    }
    let unknowns = 3 * space.count;
    if unknowns > limits.max_dofs {
        return Err(too_many(unknowns, limits, options.refine));
    }

    // A cell the surface does not cut: every one of a level has the same matrices.
    let mut whole = Vec::with_capacity(m);
    for (z, wz) in &rule {
        for (y, wy) in &rule {
            for (x, wx) in &rule {
                whole.push(QuadPoint { xi: [*x, *y, *z], weight: wx * wy * wz, inside: true });
            }
        }
    }
    let wholes: Vec<Whole> = {
        let mut scratch = Scratch::default();
        let reference = cell::integrate(&shapes, &whole);
        (0..=tree.deepest())
            .map(|level| {
                let size = grid.step(level);
                Whole {
                    stiffness: cell::stiffness(&shapes, size, &reference.inside, &lame, &mut scratch),
                    load: body_load(&force, &cell::body(&shapes, size, &reference.inside, &mut scratch)),
                }
            })
            .collect()
    };

    let stats = Stats {
        cells: grid.cells,
        inside_cells: 0,
        cut_cells: 0,
        unknowns,
        exact_cells: 0,
        depth_limited_cells: 0,
        quadrature_points: 0,
        stiffness_entries: 0,
        factor_entries: 0,
        volume: 0.0,
        surface_volume: surface.volume(),
        smallest_fraction: 1.0,
        largest_nitsche: 0.0,
        unsettled_parameters: 0,
        bounded_parameters: 0,
        fictitious,
        levels: [0; MAX_REFINE + 1],
        split_cells: cuts.iter().flatten().filter(|leaf| leaf.islands() > 1).count(),
        separated: 3 * separated,
        holding,
        gap_cells: added,
        dropped_gap_levels: 0,
        unmeasured_cells: unmeasured,
        unplaced_pieces,
        turning_cells,
        joined: false,
        rounds: 0,
        settled: 0.0,
        left_out: false,
        iterated: false,
        iterations: 0,
        iteration_error: 0.0,
        iteration_condition: 1.0,
        factor_error: 0.0,
        load_work: 0.0,
        refactored: false,
    };
    Ok(Body {
        options: *options,
        lame,
        fictitious,
        grid,
        shapes,
        normals,
        tags,
        faces,
        reach,
        force,
        solid,
        tree,
        pieces,
        cuts,
        space,
        wholes,
        surface_rule,
        piece_rule,
        stats,
    })
}

fn missing() -> Error {
    Error::Internal("an element is missing".into())
}

impl Body {
    /// The surface as the cells see it.
    fn surface(&self) -> Surface<'_> {
        Surface { normals: &self.normals, tags: &self.tags, faces: &self.faces }
    }

    fn cut_of(&self, node: usize) -> Option<&CutLeaf> {
        self.cuts.get(node).and_then(|slot| slot.as_deref())
    }

    /// The node of an element, its cell, and the matrices of the cells of its level that the
    /// surface does not cut.
    fn cell_of(&self, element: usize) -> Result<(usize, &Node, &Whole)> {
        let node = self.space.elements.get(element).copied().ok_or_else(missing)? as usize;
        let cell = self.tree.nodes.get(node).ok_or_else(missing)?;
        Ok((node, cell, self.wholes.get(usize::from(cell.level)).ok_or_else(missing)?))
    }

    /// The pieces of surface an element owns: those of its island of its cell, which are all
    /// of the cell's where it has one island.
    fn pieces_of(&self, element: usize) -> Cow<'_, [Piece]> {
        let (node, island) = (self.space.elements.get(element).map_or(usize::MAX, |node| *node as usize), self.space.island(element));
        let all = self.pieces.get(node).map(Vec::as_slice).unwrap_or_default();
        match self.cut_of(node).map(|leaf| leaf.of_piece.as_slice()).filter(|of_piece| !of_piece.is_empty()) {
            Some(of_piece) => Cow::Owned(all.iter().zip(of_piece).filter(|(_, of)| usize::from(**of) == island).map(|(piece, _)| *piece).collect()),
            None => Cow::Borrowed(all),
        }
    }

    /// The centre of the cell of an element.
    pub(crate) fn centre(&self, element: usize) -> [f64; 3] {
        let cell = self.space.elements.get(element).and_then(|node| self.tree.nodes.get(*node as usize));
        cell.map_or([0.0; 3], |cell| self.grid.fine_centre(usize::from(cell.level), cell.position()))
    }

    /// The lowest corner and the size of the cell of an element.
    pub(crate) fn frame(&self, element: usize) -> Result<([f64; 3], f64)> {
        let (_, cell, _) = self.cell_of(element)?;
        let level = usize::from(cell.level);
        Ok((self.grid.fine_lo(level, cell.position()), self.grid.step(level)))
    }

    /// The numbers of the functions of an element, as the body's unknowns are numbered now
    /// ([`system`]).
    pub(crate) fn functions(&self, element: usize) -> &[usize] {
        self.space.functions(element)
    }

    /// The functions of an element on the modes of its cell; `None` where they are the modes.
    pub(crate) fn map(&self, element: usize) -> Option<&Map> {
        self.space.map(element)
    }

    pub(crate) fn shapes(&self) -> &Shapes {
        &self.shapes
    }

    pub(crate) fn lame(&self) -> &Lame {
        &self.lame
    }

    /// The face a surface triangle is of.
    pub(crate) fn face(&self, triangle: u32) -> Option<u32> {
        self.tags.get(triangle as usize).copied()
    }

    /// The outward unit normal of a surface triangle.
    pub(crate) fn normal(&self, triangle: u32) -> Option<[f64; 3]> {
        self.normals.get(triangle as usize).copied()
    }

    /// The largest coordinate of the surface as it is solved, whatever its sign: no corner of
    /// a triangle that a piece is cut from is farther from the origin along an axis.
    pub(crate) fn reach(&self) -> f64 {
        self.reach
    }

    /// The size of the smallest cells there are.
    pub(crate) fn smallest_cell(&self) -> f64 {
        self.grid.step(self.tree.deepest())
    }

    /// The face of a piece of surface that carries a support or a load.
    pub(crate) fn carrying(&self, piece: &Piece) -> Option<u32> {
        self.surface().carrying(piece)
    }

    /// The cut cells that are not divided, by their nodes in the tree's order: the cells that
    /// own pieces of the surface.
    pub(crate) fn cut_cells(&self) -> impl Iterator<Item = usize> + '_ {
        self.tree.nodes.iter().enumerate().filter(|(_, cell)| cell.is_leaf() && cell.kind == Kind::Cut).map(|(node, _)| node)
    }

    /// The pieces of surface the cell `node` owns that lie on one of `faces`: each with its
    /// place among the cell's pieces and the outward unit normal of its triangle.
    pub(crate) fn faced<'a>(&'a self, node: usize, faces: &'a BTreeSet<u32>) -> impl Iterator<Item = (usize, &'a Piece, [f64; 3])> + 'a {
        let owned = self.pieces.get(node).map(Vec::as_slice).unwrap_or_default();
        owned.iter().enumerate().filter_map(move |(place, piece)| {
            let triangle = piece.triangle as usize;
            let (tag, normal) = (self.tags.get(triangle)?, self.normals.get(triangle)?);
            faces.contains(tag).then_some((place, piece, *normal))
        })
    }

    /// What the separate pieces of material in this body's cut cells keep
    /// ([`ISLAND_NUMBERS`]).
    pub(crate) fn island_numbers(&self) -> usize {
        let numbers = self.shapes.tables.k.saturating_pow(3);
        self.cuts.iter().flatten().fold(0usize, |sum, leaf| sum.saturating_add(kept_beyond(leaf, numbers)))
    }

    /// For each face, the cut cells that own a piece of it, in the tree's order. Every cell of
    /// the tree and every piece of surface that is read is taken from `looks`; `None` when
    /// they run out.
    pub(crate) fn cells_by_face(&self, looks: &mut usize) -> Option<BTreeMap<u32, Vec<usize>>> {
        *looks = looks.checked_sub(self.tree.nodes.len())?;
        let mut cells: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for node in self.cut_cells() {
            let owned = self.pieces.get(node).map(Vec::as_slice).unwrap_or_default();
            *looks = looks.checked_sub(owned.len())?;
            for tag in owned.iter().filter_map(|piece| self.tags.get(piece.triangle as usize)) {
                let of_face = cells.entry(*tag).or_default();
                if of_face.last() != Some(&node) {
                    of_face.push(node);
                }
            }
        }
        Some(cells)
    }

    /// How many pieces of surface the cell `node` owns.
    pub(crate) fn owned(&self, node: usize) -> usize {
        self.pieces.get(node).map_or(0, Vec::len)
    }

    /// The cut cells that are not divided and whose boxes reach into the box `lo`–`hi` or
    /// touch it, by their nodes in a fixed order. Every cell of the grid that is searched (the
    /// cells the box can reach and one more on every side, [`Grid::range`]) and every cell of
    /// the tree that is looked at is taken from `looks`; `None` when they run out.
    pub(crate) fn cut_leaves(&self, lo: [f64; 3], hi: [f64; 3], looks: &mut usize) -> Option<Vec<usize>> {
        let (grid, tree) = (&self.grid, &self.tree);
        let mut found = Vec::new();
        let range = [0, 1, 2].map(|a| grid.range(a, lo[a], hi[a]));
        let cells = range.iter().fold(1usize, |cells, (from, to)| cells.saturating_mul((to + 1).saturating_sub(*from)));
        *looks = looks.checked_sub(cells)?;
        let mut stack: Vec<u32> = Vec::new();
        for k in range[2].0..=range[2].1 {
            for j in range[1].0..=range[1].1 {
                for i in range[0].0..=range[0].1 {
                    let Some(&root) = tree.root.get(grid.index([i, j, k])).filter(|root| **root != NONE) else { continue };
                    stack.push(root);
                    // Every cell under the root at most once: the stack empties.
                    while let Some(node) = stack.pop() {
                        *looks = looks.checked_sub(1)?;
                        let Some(cell) = tree.nodes.get(node as usize) else { continue };
                        let level = usize::from(cell.level);
                        let (from, to) = (grid.fine_lo(level, cell.position()), grid.fine_hi(level, cell.position()));
                        if (0..3).any(|a| from[a] > hi[a] || to[a] < lo[a]) {
                            continue;
                        }
                        if !cell.is_leaf() {
                            stack.extend((0..8).rev().map(|child| cell.children.saturating_add(child)));
                        } else if cell.kind == Kind::Cut {
                            found.push(node as usize);
                        }
                    }
                }
            }
        }
        Some(found)
    }

    /// The element whose material the piece at `place` among those of the cut leaf `node`
    /// bounds; `None` for a piece that bounds no material its cell can tell
    /// ([`CutLeaf::unplaced`]).
    pub(crate) fn element_of_piece(&self, node: usize, place: usize) -> Result<Option<usize>> {
        let leaf = self.cut_of(node).ok_or_else(missing)?;
        if u32::try_from(place).is_ok_and(|place| leaf.unplaced.contains(&place)) {
            return Ok(None);
        }
        let island = leaf.of_piece.get(place).map_or(0, |island| usize::from(*island));
        self.space.element(node, island).map(Some).ok_or_else(missing)
    }

    /// The stiffness and the load of an element, on its functions. `bonded` are the parts of
    /// its pieces of surface where a bond takes the traction of this body ([`Joints::of`]):
    /// the element gets the bond's terms on its own functions, which are those of a support
    /// that holds every component there, or the one across the face where the two bodies
    /// slide, and one parameter for all that holds it.
    fn integrate(&self, element: usize, bonded: &[Hold]) -> Result<Integrated> {
        let (shapes, lame, grid, space) = (&self.shapes, &self.lame, &self.grid, &self.space);
        let m = shapes.len();
        let (node, cell, whole) = self.cell_of(element)?;
        let map = space.map(element);
        match cell.kind {
            Kind::Inside => {
                return Ok(Integrated {
                    stiffness: map.map(|map| map.matrix(m, &whole.stiffness)),
                    load: map.map(|map| map.vector(m, &whole.load)),
                    cut: None,
                });
            }
            // No element holds no material ([`Space`]).
            Kind::Outside => return Err(missing()),
            Kind::Cut => {}
        }
        let level = usize::from(cell.level);
        let size = grid.step(level);
        let corner = grid.fine_lo(level, cell.position());
        let island = space.island(element);
        let leaf = self.cut_of(node).ok_or_else(missing)?;
        let inside = leaf.inside.get(island).ok_or_else(missing)?;
        let pieces = self.pieces_of(element);
        let mut scratch = Scratch::default();
        let mut stiffness = cell::stiffness(shapes, size, inside, lame, &mut scratch);
        // To an island the rest of the cell is outside it: the other islands too.
        let rest;
        let outside = if leaf.inside.len() > 1 {
            let mut sum = leaf.outside.clone();
            leaf.inside.iter().enumerate().filter(|(other, _)| *other != island).for_each(|(_, other)| sum.absorb(other));
            rest = sum;
            &rest
        } else {
            &leaf.outside
        };
        if !outside.is_zero() {
            let outside = cell::stiffness(shapes, size, outside, &fictitious_material(lame, self.fictitious), &mut scratch);
            for (total, fictitious) in stiffness.iter_mut().zip(&outside) {
                *total += fictitious;
            }
        }
        let mut load = body_load(&self.force, &cell::body(shapes, size, inside, &mut scratch));
        let boundary = cell::boundary(shapes, corner, size, &pieces, bonded, &self.surface(), lame, &self.piece_rule, &mut scratch);
        for (total, surface_load) in load.iter_mut().zip(&boundary.load) {
            *total += surface_load;
        }
        let (mut nitsche, mut estimate) = (0.0, Estimate::Settled);
        if !boundary.traction.is_empty() {
            // On the cell's own modes: the functions that reach it span no more
            // ([`crate::refine`]).
            (nitsche, estimate) = cell::nitsche_parameter(shapes, &stiffness, &boundary.traction).ok_or_else(|| {
                Error::Singular(format!(
                    "cell ({}, {}, {}) of level {level} holds so little material that its stiffness is singular to working precision (move the grid with the offset, or raise the fictitious stiffness)",
                    cell.ijk[0], cell.ijk[1], cell.ijk[2]
                ))
            })?;
            for ((total, consistency), penalty) in stiffness.iter_mut().zip(&boundary.consistency).zip(&boundary.penalty) {
                *total += consistency + nitsche * penalty;
            }
            for ((total, consistency), penalty) in load.iter_mut().zip(&boundary.consistency_load).zip(&boundary.penalty_load) {
                *total += consistency + nitsche * penalty;
            }
        }
        if let Some(map) = map {
            stiffness = map.matrix(m, &stiffness);
            load = map.vector(m, &load);
        }
        // The points of a cell are counted with its first island, and so is how it was
        // integrated.
        let cut = Cut {
            nitsche,
            estimate,
            volume: 0.125 * size * size * size * inside.total(),
            points: if island == 0 { leaf.points } else { 0 },
            exact: leaf.exact,
            depth_limited: island == 0 && leaf.depth_limited,
        };
        Ok(Integrated { stiffness: Some(stiffness), load: Some(load), cut: Some(cut) })
    }

    /// The cells for each thread to hold at a time: four matrices of a cell each within
    /// [`BLOCK_BYTES`].
    fn block_size(&self) -> usize {
        let n = 3 * self.shapes.len();
        (BLOCK_BYTES / (4 * 8 * n * n)).clamp(1, MOST_BLOCK)
    }
}

/// The functions of every element of the bodies, body by body.
fn elements(bodies: &[Body]) -> Vec<&[usize]> {
    bodies.iter().flat_map(|body| (0..body.space.elements.len()).map(|element| body.space.functions(element))).collect()
}

/// The functions of every element of the bodies, body by body, and then the lists `coupled`:
/// what the unknowns are ordered by and what the matrix has entries for.
fn lists<'a>(bodies: &'a [Body], coupled: &'a [Vec<usize>]) -> Vec<&'a [usize]> {
    let mut lists = elements(bodies);
    lists.extend(coupled.iter().map(Vec::as_slice));
    lists
}

/// The energy of one step of iterative refinement of `u`, the factored solution of K u = `f`
/// ([`Stats::factor_error`]), relative to `u`'s: dᵀr / uᵀf for r = f − K u and d = K⁻¹ r, with
/// K given by its upper columns.
fn refinement_energy(columns: &UpperColumns, factor: &Factor, f: &[f64], u: &[f64]) -> Result<f64> {
    let mut r = f.to_vec();
    for k in 0..columns.n {
        let (from, to) = (columns.ptr.get(k).copied().unwrap_or(0), columns.ptr.get(k + 1).copied().unwrap_or(0));
        let uk = u.get(k).copied().unwrap_or(0.0);
        for (i, v) in columns.idx.get(from..to).unwrap_or_default().iter().zip(columns.val.get(from..to).unwrap_or_default()) {
            if let Some(slot) = r.get_mut(*i) {
                *slot -= v * uk;
            }
            if *i != k {
                let ui = u.get(*i).copied().unwrap_or(0.0);
                if let Some(slot) = r.get_mut(k) {
                    *slot -= v * ui;
                }
            }
        }
    }
    let mut d = r.clone();
    factor.solve(&mut d)?;
    let (num, den) = (crate::dense::dot(&d, &r), crate::dense::dot(u, f));
    Ok(if den > 0.0 && num.is_finite() { num.abs() / den } else { 0.0 })
}

/// How a system was solved: whether by an iteration, its steps and its last estimate, whether
/// it gave way to the factorization ([`Stats::iterated`], [`Stats::iterations`],
/// [`Stats::iteration_error`], [`Stats::refactored`]), and the entries of the factors the
/// system was solved with.
struct Iterated {
    settled: bool,
    steps: usize,
    error: f64,
    condition: f64,
    factor_error: f64,
    refactored: bool,
    entries: usize,
}

impl Default for Iterated {
    fn default() -> Self {
        Iterated { settled: false, steps: 0, error: 0.0, condition: 1.0, factor_error: 0.0, refactored: false, entries: 0 }
    }
}

/// Solve the system of `stiffness` and `load`, which is that of `bodies` and `joints` as
/// [`system`] numbers them, by iterating on it ([`Options::solver`]).
fn iterate(
    mut stiffness: Csr<f64>,
    mut load: Vec<f64>,
    bodies: &[Body],
    joints: &Joints,
    limits: &Limits,
    refine: usize,
) -> Result<(Vec<f64>, Iterated)> {
    let modes = stiffness.n / 3;
    let elements = elements(bodies);
    let coupled = joints.unions(bodies);
    let coupled: Vec<&[usize]> = coupled.iter().map(Vec::as_slice).collect();
    // The functions of the coarse level.
    let mut linear = vec![false; modes];
    for mode in bodies.iter().flat_map(|body| body.space.linear_modes()) {
        if let Some(flag) = linear.get_mut(mode) {
            *flag = true;
        }
    }
    // η²: the smallest of the bodies' fictitious stiffnesses, and no more than the one a step
    // has when none is asked for.
    let tolerance = bodies.iter().map(|body| body.fictitious).fold(Options::FICTITIOUS, f64::min);
    let batch = bodies.iter().map(Body::block_size).min().unwrap_or(1);

    let own = condense::own(modes, &elements, &coupled);
    condense::condense(&mut stiffness, &mut load, &elements, &own, batch)?;
    let kept = |mode: usize| !condense::is_own(&own, mode);
    // What factoring the system of the other unknowns would take.
    let work = fieldcraft_solver::cholesky::work(&condense::part(&stiffness, kept).1);
    let mut levels = {
        let blocks = schwarz::patches(modes, &elements, &coupled, &own);
        Schwarz::new(&stiffness, &own, &linear, &blocks, limits.max_factor_entries)?
    };
    // As many steps as take the factorization's multiplications: a step has a product with
    // the matrix, a multiplication for every entry it reads, and two substitutions with every
    // factor of the preconditioner. A system with nothing to multiply has no unknowns left
    // and no step to take.
    let step = condense::entries(&stiffness, &own) as f64 + levels.levels.multiplications();
    let most = if step > 0.0 { (work.multiplications / step).ceil() as usize } else { 0 };
    let mut right = load.clone();
    for (unknown, value) in right.iter_mut().enumerate() {
        if !kept(unknown / 3) {
            *value = 0.0;
        }
    }
    let (mut u, run) = iterative::solve(
        &right,
        &mut |p: &[f64], q: &mut [f64]| condense::times(&stiffness, &own, p, q),
        &mut |r: &[f64], z: &mut [f64]| levels.apply(r, z),
        tolerance,
        most,
        &|| Error::check().is_err(),
    )?;
    drop(right);
    let mut iterated = Iterated {
        settled: run.settled,
        steps: run.steps,
        error: run.error,
        condition: run.condition,
        factor_error: 0.0,
        refactored: !run.settled,
        entries: levels.levels.entries(),
    };
    drop(levels);
    if !run.settled {
        // Not settled within the work of the factorization: the factorization, then, where its
        // factor fits, which the count of its work has said already.
        if work.entries > limits.max_factor_entries {
            return Err(Error::Limit(format!(
                "the iteration did not settle in {most} steps, the work of a factorization, and the factorization needs {} entries; \
                 the limit is {} ({})",
                work.entries,
                limits.max_factor_entries,
                smaller(refine)
            )));
        }
        let (unknowns, columns) = condense::part(&stiffness, kept);
        let factor = Factor::new(&columns, limits.max_factor_entries).map_err(|e| factor_error(e, refine))?;
        let right: Vec<f64> = unknowns.iter().map(|unknown| load.get(*unknown).copied().unwrap_or(0.0)).collect();
        let mut found = right.clone();
        factor.solve(&mut found)?;
        iterated.factor_error = refinement_energy(&columns, &factor, &right, &found)?;
        drop(columns);
        u.fill(0.0);
        for (unknown, value) in unknowns.iter().zip(found) {
            if let Some(slot) = u.get_mut(*unknown) {
                *slot = value;
            }
        }
        iterated.entries = factor.entries();
    }
    condense::recover(&stiffness, &load, &elements, &own, batch, &mut u)?;
    Ok((u, iterated))
}

/// The second step of [`solve_at`], for one body or for several that bonds join
/// ([`crate::bonds`]): the unknowns of all `bodies` numbered together in a fill-reducing order,
/// their cells and the blocks of the `joints` added up into one matrix, and the matrix factored
/// or iterated on ([`Options::solver`], the one choice of the bodies). The solutions come in
/// the bodies' order, each on its body's unknowns alone.
/// `before` holds the entries of the stiffness and of its factor in the solve before, when
/// there was one ([`Round::before`]). The unknowns of the bodies are renumbered in place: after
/// an error they are numbered as the step that failed left them, and the bodies are of no
/// further use.
pub(crate) fn system(bodies: &mut [Body], joints: &Joints, before: Option<(usize, usize)>, limits: &Limits) -> Result<Vec<Solved>> {
    let refine = bodies.iter().map(|body| body.options.refine).max().unwrap_or(0);
    let solver = one_solver(bodies.iter().map(|body| body.options.solver))?;
    // The unknowns of the bodies one after another, for a start.
    let mut total = 0usize;
    for body in bodies.iter_mut() {
        let first = total;
        total = total.saturating_add(body.space.count);
        if first > 0 {
            body.space.renumber_with(|mode| mode.checked_add(first))?;
        }
    }
    let unknowns = total.saturating_mul(3);
    if unknowns > limits.max_dofs {
        return Err(too_many(unknowns, limits, refine));
    }
    // Nested dissection by elements: the functions of a cell all couple, so a separator is
    // the functions two groups of cells share, not a layer of functions through the cells. A
    // pair of cells that a bond couples is an element here as well, at the middle of the two.
    let order = {
        let bodies = &*bodies;
        let coupled = joints.unions(bodies);
        let cells = bodies.iter().flat_map(|body| (0..body.space.elements.len()).map(|element| body.centre(element)));
        let centres: Vec<[f64; 3]> = cells.chain(joints.centres(bodies)).collect();
        element_dissection(total, &lists(bodies, &coupled), &centres)
    };
    let position = places(&order, total)?;
    drop(order);
    for body in bodies.iter_mut() {
        body.space.renumber_with(|mode| position.get(mode).copied())?;
    }

    let (u, mut solved) = {
        let bodies = &*bodies;
        let layout = DofLayout::uniform(0..total as u32, DofSet::TRANSLATIONS);
        if layout.dofs() != unknowns {
            return Err(Error::Internal("the layout does not hold three unknowns per mode".into()));
        }
        let (mut stiffness, stiffness_entries) = {
            // Nine entries for each pair of functions that share a cell, or two cells that a
            // bond couples.
            let coupled = joints.unions(bodies);
            let graph = NodeGraph::bounded(total, &lists(bodies, &coupled), MAX_MATRIX_ENTRIES / 9)
                .map_err(|pairs| too_large(pairs.saturating_mul(9), refine))?;
            let entries = graph.entries(&layout);
            // A round of [`Options::adapt`] is refused here, after its cut cells are integrated
            // and before the cell matrices are formed and the system is factored, when its
            // factor cannot fit: the larger system of the same part is taken to have no fewer
            // entries of the factor for each of the stiffness than the solve before it had (the
            // fill of a nested dissection grows with the system). Only where the system must
            // be factored: one that may be iterated on is not held to its factor.
            let before = before.filter(|_| solver == Solver::Factor);
            if let Some((stiffness, factor)) = before.filter(|(stiffness, _)| *stiffness > 0 && entries >= *stiffness) {
                let least = entries as f64 * factor as f64 / stiffness as f64;
                if least > limits.max_factor_entries as f64 {
                    return Err(Error::Limit(format!(
                        "the factorization would need {least:.0} entries or more; the limit is {} ({})",
                        limits.max_factor_entries,
                        smaller(refine)
                    )));
                }
            }
            (graph.zero_matrix(&layout), entries)
        };
        let mut load = vec![0.0; unknowns];

        // Assembly, body by body and its elements in order; then the blocks of the bonds, each
        // with the parameter of the cell whose traction it takes.
        let mut solved = Vec::with_capacity(bodies.len());
        for (at, body) in bodies.iter().enumerate() {
            let mut own = body.add_cells(at, joints, &mut stiffness, &layout, &mut load)?;
            own.stats.stiffness_entries = stiffness_entries;
            solved.push(own);
        }
        let parameter = |(body, element): (usize, usize)| solved.get(body).and_then(|own| own.nitsche.get(element)).copied().unwrap_or(0.0);
        joints.add_blocks(bodies, &parameter, &mut stiffness, &layout)?;

        // The solution: by the factorization, unless the system is to be iterated on or its
        // factor does not fit and it may be.
        let mut stiffness = Some(stiffness);
        let load_copy = load.clone();
        let mut u = load;
        let mut iterated = Iterated::default();
        if solver != Solver::Iterate
            && let Some(matrix) = stiffness.as_ref()
        {
            let columns = UpperColumns::from_symmetric(matrix);
            match Factor::plan(&columns, limits.max_factor_entries) {
                Err(FactorError::TooLarge { .. }) if solver == Solver::Auto => {}
                Err(e) => return Err(factor_error(e, refine)),
                Ok(plan) => {
                    // The factorization reads the columns, and the matrix is not needed once
                    // it is copied there.
                    stiffness = None;
                    let factor = plan.factor().map_err(|e| factor_error(e, refine))?;
                    iterated.entries = factor.entries();
                    let right = u.clone();
                    factor.solve(&mut u)?;
                    iterated.factor_error = refinement_energy(&columns, &factor, &right, &u)?;
                }
            }
        }
        if let Some(stiffness) = stiffness {
            (u, iterated) = iterate(stiffness, u, bodies, joints, limits, refine)?;
        }
        let work = crate::dense::dot(&load_copy, &u);
        drop(load_copy);
        for solved in &mut solved {
            solved.stats.factor_entries = iterated.entries;
            solved.stats.iterated = iterated.settled;
            solved.stats.iterations = iterated.steps;
            solved.stats.iteration_error = iterated.error;
            solved.stats.iteration_condition = iterated.condition;
            solved.stats.factor_error = iterated.factor_error;
            solved.stats.load_work = work;
            solved.stats.refactored = iterated.refactored;
        }
        if u.iter().any(|x| !x.is_finite()) {
            return Err(Error::Singular("the solution is not finite: the stiffness is singular to working precision".into()));
        }
        (u, solved)
    };

    // To each body its own unknowns, numbered from nothing in the order they have among all.
    if let ([_], [only]) = (&*bodies, &mut solved[..]) {
        only.u = u;
        return Ok(solved);
    }
    let mut first = 0usize;
    for (body, solved) in bodies.iter_mut().zip(&mut solved) {
        let count = body.space.count;
        let mut own: Vec<usize> = position.get(first..first.saturating_add(count)).ok_or_else(missing)?.to_vec();
        own.sort_unstable();
        solved.u = own.iter().flat_map(|mode| (0..3).map(move |i| 3 * mode + i)).map(|at| u.get(at).copied().unwrap_or(0.0)).collect();
        body.space.renumber_with(|mode| own.binary_search(&mode).ok())?;
        first += count;
    }
    Ok(solved)
}

impl Body {
    /// Add the cells of this body, the body `at` of a [`system`], to the system's `stiffness`
    /// and `load`, element by element in order, and return what they leave behind: the
    /// parameters, the fractions and the statistics, with no solution yet.
    fn add_cells(&self, at: usize, joints: &Joints, stiffness: &mut Csr<f64>, layout: &DofLayout, load: &mut [f64]) -> Result<Solved> {
        let (space, grid) = (&self.space, &self.grid);
        let elements = space.elements.len();
        let mut stats = self.stats;
        let mut nitsche = vec![0.0; elements];
        let mut fractions = vec![1.0; elements];
        for block in fieldcraft_parallel::blocks(elements, self.block_size()) {
            let first = block.start;
            let cells = fieldcraft_parallel::map(block.len(), |i| self.integrate(first + i, joints.of(at, first + i)));
            for (i, integrated) in cells.into_iter().enumerate() {
                let integrated = integrated?;
                let element = first + i;
                let (_, cell, whole) = self.cell_of(element)?;
                let island = space.island(element);
                let nodes = space.functions(element);
                let (cell_stiffness, cell_load) =
                    (integrated.stiffness.as_ref().unwrap_or(&whole.stiffness), integrated.load.as_ref().unwrap_or(&whole.load));
                add_block(stiffness, layout, nodes, DofSet::TRANSLATIONS, cell_stiffness)?;
                for (a, mode) in nodes.iter().enumerate() {
                    for i in 0..3 {
                        if let (Some(total), Some(value)) = (load.get_mut(3 * mode + i), cell_load.get(3 * a + i)) {
                            *total += value;
                        }
                    }
                }
                let size = grid.step(usize::from(cell.level));
                // A cell is counted with its first island.
                if island == 0
                    && let Some(count) = stats.levels.get_mut(usize::from(cell.level))
                {
                    *count += 1;
                }
                match integrated.cut {
                    Some(cut) => {
                        stats.cut_cells += usize::from(island == 0);
                        stats.exact_cells += usize::from(island == 0 && cut.exact);
                        stats.depth_limited_cells += usize::from(cut.depth_limited);
                        stats.quadrature_points += cut.points;
                        stats.volume += cut.volume;
                        stats.smallest_fraction = stats.smallest_fraction.min(cut.volume / (size * size * size));
                        if let Some(fraction) = fractions.get_mut(element) {
                            *fraction = cut.volume / (size * size * size);
                        }
                        stats.largest_nitsche = stats.largest_nitsche.max(cut.nitsche);
                        stats.unsettled_parameters += usize::from(cut.estimate == Estimate::Unsettled);
                        stats.bounded_parameters += usize::from(cut.estimate == Estimate::Bound);
                        if let Some(parameter) = nitsche.get_mut(element) {
                            *parameter = cut.nitsche;
                        }
                    }
                    None => {
                        stats.inside_cells += 1;
                        stats.volume += size * size * size;
                    }
                }
            }
        }
        Ok(Solved { u: Vec::new(), nitsche, fractions, stats })
    }
}

impl Body {
    /// The third step of [`solve_at`]: what is read from the solution of the body's
    /// [`system`], and the solution itself.
    pub(crate) fn finish(self, solved: Solved) -> Result<Solution> {
        let Solved { u, nitsche, fractions, stats } = solved;
        let (shapes, lame, grid, space) = (&self.shapes, &self.lame, &self.grid, &self.space);
        let elements = space.elements.len();
        let block_size = self.block_size();
        // The strain energy of the part: ½ uᵀ K u element by element, in the modes of its cell,
        // with the stiffness of the part alone.
        let mut strain_energy = 0.0;
        let top = top_modes(&shapes.modes, self.options.degree, self.options.basis == Basis::Trunk);
        let mut surplus = Vec::with_capacity(elements);
        for block in fieldcraft_parallel::blocks(elements, block_size) {
            let first = block.start;
            let energies = fieldcraft_parallel::map(block.len(), |i| {
                let element = first + i;
                let Ok((node, cell, whole)) = self.cell_of(element) else { return (0.0, 0.0) };
                let local = space.local(element, &u);
                let own;
                let k = match self.cut_of(node).and_then(|leaf| leaf.inside.get(space.island(element))) {
                    Some(moments) => {
                        own = cell::stiffness(shapes, grid.step(usize::from(cell.level)), moments, lame, &mut Scratch::default());
                        &own
                    }
                    None => &whole.stiffness,
                };
                element_energies(k, &local, &top)
            });
            for (energy, most) in energies {
                strain_energy += energy;
                surplus.push(most);
            }
        }

        // The reactions of the supported faces.
        let on_surface = self.surface();
        let supported: Vec<usize> = (0..elements).filter(|element| on_surface.supports(&self.pieces_of(*element))).collect();
        let mut reactions: BTreeMap<u32, [f64; 3]> = BTreeMap::new();
        for block in fieldcraft_parallel::blocks(supported.len(), block_size) {
            let first = block.start;
            let cells = fieldcraft_parallel::map(block.len(), |i| {
                let mut own: BTreeMap<u32, [f64; 3]> = BTreeMap::new();
                let Some(&element) = supported.get(first + i) else { return own };
                let Ok((_, cell, _)) = self.cell_of(element) else { return own };
                let level = usize::from(cell.level);
                let local = space.local(element, &u);
                let parameter = nitsche.get(element).copied().unwrap_or(0.0);
                let corner = grid.fine_lo(level, cell.position());
                let pieces = self.pieces_of(element);
                cell::reaction(shapes, corner, grid.step(level), &pieces, &on_surface, lame, &self.surface_rule, parameter, &local, &mut own);
                own
            });
            // Element by element, in order.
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

        // The cells of several islands, for reading the solution: which island a point is in.
        let mut split = BTreeMap::new();
        for (node, leaf) in self.cuts.iter().enumerate() {
            if let (Some(leaf), Some(owned), Ok(node)) =
                (leaf.as_ref().filter(|leaf| !leaf.of_piece.is_empty()), self.pieces.get(node), u32::try_from(node))
            {
                split.insert(node, (owned.clone(), leaf.of_piece.clone()));
            }
        }
        let Body { grid, shapes, lame, tree, space, solid, .. } = self;
        Ok(Solution { grid, shapes, lame, tree, space, solid: Arc::new(solid), split, fractions, u, stats, surplus, strain_energy, reactions })
    }
}

#[cfg(test)]
pub(crate) mod tests {
    //! Patch tests with cells divided as a test asks, whatever the surface: the constant stress
    //! of a block in tension and the linear stress of a bar hanging under its own weight
    //! (S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill 1970). Both
    //! fields are polynomials of the cells' degree, so a conforming, linearly independent basis
    //! gives them exactly however the cells are divided.

    use super::*;
    use fieldcraft_mesh::surface::SurfaceOptions;

    /// The finest level is capped at [`MAX_REFINE`] whatever levels are asked for: their sum
    /// does not overflow, and the levels at gaps count only where pieces are told apart.
    #[test]
    fn the_finest_level_takes_any_levels() {
        let levels = |refine, adapt, gaps, separate| Options { refine, adapt, gaps, separate, ..Options::new(1.0) }.finest();
        assert_eq!(levels(1, 2, 3, true), 6.min(MAX_REFINE));
        assert_eq!(levels(1, 2, 3, false), 3);
        assert_eq!(levels(usize::MAX, 1, 0, false), MAX_REFINE);
        assert_eq!(levels(1, usize::MAX, usize::MAX, true), MAX_REFINE);
    }

    /// A box from the origin to `size`, the face at the lower end of axis a tagged 2a and the
    /// one at its upper end 2a + 1.
    fn block(size: [f64; 3]) -> BoundarySurface {
        let (positions, triangles, tags) = block_of(size);
        BoundarySurface::new(&positions, &triangles, &tags, &SurfaceOptions::default()).unwrap()
    }

    /// The points, triangles and face tags of [`block`].
    fn block_of(size: [f64; 3]) -> (Vec<[f64; 3]>, Vec<[u32; 3]>, Vec<u32>) {
        let (mut positions, mut triangles, mut tags) = (Vec::new(), Vec::new(), Vec::new());
        for axis in 0..3 {
            let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
            for side in 0..2 {
                let corner = |tb: f64, tc: f64| {
                    let mut p = [0.0; 3];
                    p[axis] = side as f64 * size[axis];
                    p[b] = tb * size[b];
                    p[c] = tc * size[c];
                    p
                };
                let base = positions.len() as u32;
                positions.extend([corner(0.0, 0.0), corner(1.0, 0.0), corner(1.0, 1.0), corner(0.0, 1.0)]);
                // Counter-clockwise seen from outside.
                triangles.extend(if side == 1 {
                    [[base, base + 1, base + 2], [base, base + 2, base + 3]]
                } else {
                    [[base, base + 2, base + 1], [base, base + 3, base + 2]]
                });
                tags.extend([(2 * axis + side) as u32; 2]);
            }
        }
        (positions, triangles, tags)
    }

    const STEEL: Material = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
    const SIZE: [f64; 3] = [0.75, 0.5, 0.25];
    const STRESS: f64 = 100e6;

    /// About a third of the cells of every level, by where they are: divided cells next to
    /// undivided ones of the same and of other levels.
    fn scattered(level: usize, lo: [f64; 3], size: f64) -> bool {
        let at = lo.map(|x| (x / size).floor() as i64);
        (at[0] + 2 * at[1] + 3 * at[2] + level as i64).rem_euclid(3) == 0
    }

    /// The block in tension along x with sliding supports on its three lower faces: the largest
    /// errors of the displacement (over the elongation) and the stress (over σ₀), and the
    /// solution.
    fn tension(options: &Options, marker: Marker) -> (f64, f64, Solution) {
        let (supports, loads) = pulled();
        let solution = solve_marked(&block(SIZE), &STEEL, &supports, &loads, options, &Limits::default(), Some(marker), &Round::default()).unwrap().0;
        let elongation = STRESS * SIZE[0] / STEEL.young;
        let (mut displacement, mut stress) = (0.0f64, 0.0f64);
        for fx in [0.0, 0.07, 0.31, 0.5, 0.88, 1.0] {
            for fy in [0.0, 0.23, 0.6, 1.0] {
                for fz in [0.0, 0.41, 1.0] {
                    let x = [fx * SIZE[0], fy * SIZE[1], fz * SIZE[2]];
                    let exact =
                        [STRESS * x[0] / STEEL.young, -STEEL.poisson * STRESS * x[1] / STEEL.young, -STEEL.poisson * STRESS * x[2] / STEEL.young];
                    let (u, s) = (solution.displacement(x).unwrap(), solution.stress(x).unwrap());
                    // A maximum passes over what is no number.
                    assert!(u.iter().chain(&s).all(|value| value.is_finite()), "{x:?}: {u:?}, {s:?}");
                    for i in 0..3 {
                        displacement = displacement.max((u[i] - exact[i]).abs() / elongation);
                    }
                    stress = stress.max((s[0] - STRESS).abs() / STRESS);
                    for component in &s[1..] {
                        stress = stress.max(component.abs() / STRESS);
                    }
                }
            }
        }
        (displacement, stress, solution)
    }

    fn check_tension(name: &str, options: &Options, marker: Marker, tolerance: f64) -> Solution {
        let (displacement, stress, solution) = tension(options, marker);
        let stats = &solution.stats;
        let volume = SIZE[0] * SIZE[1] * SIZE[2];
        println!(
            "{name}: leaves by level {:?}, {} unknowns, volume error {:.1e}, smallest fraction {:.1e}, displacement error {displacement:.1e}, stress error {stress:.1e}",
            &stats.levels[..=options.refine],
            stats.unknowns,
            (stats.volume - volume).abs() / volume,
            stats.smallest_fraction
        );
        assert!(stats.levels[1..].iter().sum::<usize>() > 0, "{name}: no cell is divided");
        assert_eq!(stats.levels.iter().sum::<usize>(), stats.inside_cells + stats.cut_cells);
        assert!((stats.volume - volume).abs() < 1e-12 * volume, "{name}: volume {}", stats.volume);
        assert!(displacement < tolerance && stress < tolerance, "{name}: displacement error {displacement:.3e}, stress error {stress:.3e}");
        let force = STRESS * SIZE[1] * SIZE[2];
        let reaction = |face: u32| solution.reactions.iter().find(|r| r.face == face).unwrap().force;
        assert!((reaction(0)[0] + force).abs() < 1e-6 * force, "{name}: reaction {:?}", reaction(0));
        assert!(reaction(2)[1].abs() < tolerance * force && reaction(4)[2].abs() < tolerance * force);
        let energy = 0.5 * STRESS * STRESS / STEEL.young * volume;
        assert!((solution.strain_energy - energy).abs() < 2.0 * tolerance * energy, "{name}: energy {} vs {energy}", solution.strain_energy);
        solution
    }

    /// Every face on a plane of the grid, so nothing is fictitious: the constant stress is found
    /// to rounding with one cell divided, with cells of three levels scattered through the
    /// block, in the tensor product and in the trunk space.
    #[test]
    fn constant_stress_with_divided_cells_is_exact() {
        let first: Marker = &|level, lo, _| level == 0 && lo == [0.0; 3];
        for degree in [1, 2, 3] {
            let options = Options { degree, refine: 1, ..Options::new(0.25) };
            let solution = check_tension(&format!("one cell divided, degree {degree}"), &options, first, 1e-9);
            assert_eq!(solution.stats.levels[..2], [5, 8]);
            // The unknowns by hand. The grid's 3 × 2 × 1 cells have (3p + 1)(2p + 1)(p + 1)
            // functions; those of the divided cell that no other cell shares are handed down
            // to its children: all but the ones on its two faces to its neighbours, p² (p + 1).
            // The children, a grid of 2 × 2 × 2, have (2p + 1)³ less the ones on those two
            // faces, where the finer functions vanish: 2p · 2p · (2p + 1).
            let p = degree;
            let coarse = (3 * p + 1) * (2 * p + 1) * (p + 1) - p * p * (p + 1);
            assert_eq!(solution.stats.unknowns, 3 * (coarse + 2 * p * 2 * p * (2 * p + 1)), "degree {degree}");
        }
        for (degree, basis, refine) in
            [(2, Basis::Tensor, 2), (3, Basis::Tensor, 2), (3, Basis::Trunk, 2), (4, Basis::Trunk, 2), (2, Basis::Tensor, 3)]
        {
            let options = Options { degree, basis, refine, ..Options::new(0.25) };
            let solution = check_tension(&format!("scattered, degree {degree}, {basis:?}, {refine} levels"), &options, &scattered, 1e-9);
            assert!(solution.stats.levels[refine] > 0, "cells of level {refine}: {:?}", solution.stats.levels);
            assert!((solution.stats.smallest_fraction - 1.0).abs() < 1e-12);
        }
    }

    /// The faces anywhere in their cells: cut cells are divided too, and what is left is the
    /// fictitious stiffness, as without refinement (`tests/patch.rs`).
    #[test]
    fn constant_stress_with_divided_cut_cells() {
        for (degree, basis) in [(2, Basis::Tensor), (3, Basis::Tensor), (3, Basis::Trunk)] {
            let options = Options { degree, basis, refine: 2, offset: [0.31, 0.62, 0.13], ..Options::new(0.25) };
            let solution = check_tension(&format!("cut cells, degree {degree}, {basis:?}"), &options, &scattered, 5e-3);
            assert!(solution.stats.levels[2] > 0 && solution.stats.smallest_fraction < 0.1);
        }
    }

    /// A bar hanging from its upper face under its own weight, with Poisson's ratio zero: the
    /// stress σ_zz = ρ g z grows linearly from the free lower end and the displacement
    /// u_z = ρ g (z² − L²) / 2E is quadratic, which degree 2 holds.
    fn hanging(options: &Options, marker: Marker, tolerance: f64) {
        let material = Material { young: 70e9, poisson: 0.0, density: 2700.0 };
        let (size, gravity) = ([0.5, 0.25, 1.0], 9.81);
        let supports = [Support { face: 5, fixed: [true; 3], value: [0.0; 3] }];
        let loads = [Load::Gravity { acceleration: [0.0, 0.0, -gravity] }];
        let solution =
            solve_marked(&block(size), &material, &supports, &loads, options, &Limits::default(), Some(marker), &Round::default()).unwrap().0;
        let weight = material.density * gravity;
        let scale = weight * size[2] * size[2] / (2.0 * material.young);
        let (mut displacement, mut stress) = (0.0f64, 0.0f64);
        for fx in [0.0, 0.3, 0.5, 1.0] {
            for fy in [0.0, 0.45, 1.0] {
                for fz in [0.0, 0.07, 0.25, 0.5, 0.62, 0.875, 1.0] {
                    let x = [fx * size[0], fy * size[1], fz * size[2]];
                    let exact = weight * (x[2] * x[2] - size[2] * size[2]) / (2.0 * material.young);
                    let (u, s) = (solution.displacement(x).unwrap(), solution.stress(x).unwrap());
                    // A maximum passes over what is no number.
                    assert!(u.iter().chain(&s).all(|value| value.is_finite()), "{x:?}: {u:?}, {s:?}");
                    displacement = displacement.max((u[2] - exact).abs() / scale).max(u[0].abs() / scale).max(u[1].abs() / scale);
                    stress = stress.max((s[2] - weight * x[2]).abs() / (weight * size[2]));
                    for component in [s[0], s[1], s[3], s[4], s[5]] {
                        stress = stress.max(component.abs() / (weight * size[2]));
                    }
                }
            }
        }
        let stats = &solution.stats;
        let volume = size[0] * size[1] * size[2];
        println!(
            "hanging bar, degree {}, {:?}: leaves by level {:?}, {} unknowns, smallest fraction {:.1e}, displacement error {displacement:.1e}, stress error {stress:.1e}",
            options.degree,
            options.basis,
            &stats.levels[..=options.refine],
            stats.unknowns,
            stats.smallest_fraction
        );
        assert!(stats.levels[options.refine] > 0, "{:?}", stats.levels);
        assert!(displacement < tolerance && stress < tolerance, "displacement error {displacement:.3e}, stress error {stress:.3e}");
        // The support carries the weight, and the energy is ½ ∫ σ² / E.
        let reaction = solution.reactions.iter().find(|r| r.face == 5).unwrap().force;
        assert!((reaction[2] - weight * volume).abs() < 1e-6 * weight * volume, "{reaction:?}");
        assert!(reaction[0].abs() + reaction[1].abs() < tolerance.max(1e-6) * weight * volume, "{reaction:?}");
        let energy = weight * weight * volume * size[2] * size[2] / (6.0 * material.young);
        assert!((solution.strain_energy - energy).abs() < 2.0 * tolerance * energy, "energy {} vs {energy}", solution.strain_energy);
    }

    #[test]
    fn linear_stress_with_divided_cells() {
        for (degree, basis) in [(2, Basis::Tensor), (3, Basis::Tensor), (2, Basis::Trunk), (4, Basis::Trunk)] {
            // Faces on planes of the grid: exact to rounding.
            hanging(&Options { degree, basis, refine: 2, ..Options::new(0.25) }, &scattered, 1e-9);
        }
        // Cut cells divided: to the fictitious stiffness.
        hanging(&Options { degree: 2, refine: 2, offset: [0.31, 0.62, 0.13], ..Options::new(0.25) }, &scattered, 5e-3);
        hanging(&Options { degree: 3, refine: 2, offset: [0.31, 0.62, 0.13], ..Options::new(0.25) }, &scattered, 5e-3);
    }

    /// A solution tells how full the cell at a point is, and how large: in a block in tension
    /// whose first cells hold a millionth of their volume.
    #[test]
    fn a_solution_tells_how_full_and_how_large_the_cell_at_a_point_is() {
        let options = Options { degree: 2, offset: [1.0 - 1e-6, 0.0, 0.0], ..Options::new(0.25) };
        let (_, _, solution) = tension(&options, &scattered);
        assert_eq!(solution.stats.levels[0], solution.stats.cut_cells);
        for x in [[1e-7, 0.2, 0.1], [0.0, 0.0, 0.0], [2e-7, 0.5, 0.25]] {
            let fraction = solution.material_fraction(x).unwrap();
            assert!((fraction - 1e-6).abs() < 1e-9, "{x:?}: {fraction}");
        }
        // The cells beside them are full, and a point outside the cells has no fraction.
        assert!((solution.material_fraction([0.1, 0.2, 0.1]).unwrap() - 1.0).abs() < 1e-12);
        assert!(solution.material_fraction([5.0, 0.2, 0.1]).is_none());
        assert_eq!((solution.cell_size([0.1, 0.2, 0.1]), solution.cell_size([5.0, 0.2, 0.1])), (Some(0.25), None));
        // Read together, the size and the values are those read one by one.
        for x in [[1e-7, 0.2, 0.1], [0.1, 0.2, 0.1], [0.6, 0.4, 0.3], [5.0, 0.2, 0.1]] {
            let apart = solution.cell_size(x).zip(solution.at(x)).map(|(size, (u, stress))| (size, u, stress));
            assert_eq!(solution.sample(x), apart, "{x:?}");
        }
    }

    /// The sliding supports on the block's three lower faces and the pull on its upper x face,
    /// which [`tension`] solves with.
    fn pulled() -> ([Support; 3], [Load; 1]) {
        let slide = |face: u32, axis: usize| Support { face, fixed: [0, 1, 2].map(|a| a == axis), value: [0.0; 3] };
        ([slide(0, 0), slide(2, 1), slide(4, 2)], [Load::Traction { face: 1, traction: [STRESS, 0.0, 0.0] }])
    }

    /// A point on the plane between a divided cell and its neighbour, or between two cells of a
    /// divided one, is found in a cell that holds material, with the displacement the field has
    /// there.
    #[test]
    fn points_between_cells_of_different_levels_are_located() {
        let options = Options { degree: 2, refine: 2, offset: [0.31, 0.62, 0.13], ..Options::new(0.25) };
        let (_, _, solution) = tension(&options, &scattered);
        for x in [[0.0; 3], SIZE, [0.19, 0.13, 0.12], [0.065, 0.005, 0.245], [0.75, 0.25, 0.0]] {
            assert!(solution.displacement(x).is_some(), "{x:?}");
        }
        assert!(solution.displacement([5.0, 0.2, 0.1]).is_none() && solution.displacement([f64::NAN; 3]).is_none());
        // The middle of a divided cell lies on the three planes between its children, and the
        // middles of its faces on a plane of its own level as well, which a neighbour that is
        // not divided shares.
        let elongation = STRESS * SIZE[0] / STEEL.young;
        let mut on_planes = 0;
        for cell in solution.tree.nodes.iter().filter(|cell| !cell.is_leaf()) {
            let (level, at) = (usize::from(cell.level), cell.position());
            let (lo, hi) = (solution.grid.fine_lo(level, at), solution.grid.fine_hi(level, at));
            let middle = [0, 1, 2].map(|a| solution.grid.fine_plane(a, level + 1, 2 * at[a] + 1));
            let mut points = vec![middle];
            for a in 0..3 {
                for end in [lo[a], hi[a]] {
                    let mut x = middle;
                    x[a] = end;
                    points.push(x);
                }
            }
            for x in points.into_iter().filter(|x| (0..3).all(|a| x[a] > 0.0 && x[a] < SIZE[a])) {
                let u = solution.displacement(x).unwrap_or_else(|| panic!("{x:?} is in no cell"));
                assert!((u[0] - STRESS * x[0] / STEEL.young).abs() < 5e-3 * elongation, "{x:?}: {u:?}");
                on_planes += 1;
            }
        }
        assert!(on_planes > 20, "{on_planes} points on planes between cells");

        // A face of the part on the plane between two children of which the upper holds no
        // material: a point on it is in the lower one.
        let size = [0.625, 0.5, 0.25];
        let (supports, loads) = pulled();
        let whole: Marker = &|level, _, _| level == 0;
        let options = Options { degree: 2, refine: 1, ..Options::new(0.25) };
        let solution = solve_marked(&block(size), &STEEL, &supports, &loads, &options, &Limits::default(), Some(whole), &Round::default()).unwrap().0;
        assert_eq!(solution.stats.levels[..2], [0, 40]);
        for (y, z) in [(0.1, 0.1), (0.25, 0.125), (0.0, 0.0), (0.5, 0.25)] {
            let u = solution.displacement([size[0], y, z]).unwrap_or_else(|| panic!("({y}, {z}) on the face is in no cell"));
            assert!((u[0] - STRESS * size[0] / STEEL.young).abs() < 1e-9 * elongation, "({y}, {z}): {u:?}");
        }
    }

    /// Levels above the limit are refused, by the name of the option, and so are levels whose
    /// cells the coordinates do not resolve: 2²⁹ m from the origin a cell of 2⁻¹⁷ m divided
    /// four times is four of the numbers there wide, which is the least a cell may be
    /// (`Grid::over`), less what the block's own size adds to the coordinates.
    #[test]
    fn levels_that_cannot_be_are_refused() {
        let (supports, loads) = pulled();
        let refused = |surface: &BoundarySurface, options: Options, word: &str| {
            let result = solve(surface, &STEEL, &supports, &loads, &options, &Limits::default());
            assert!(matches!(&result, Err(Error::Invalid(message)) if message.contains(word)), "{word}: {:?}", result.map(|solution| solution.stats));
        };
        let near = block(SIZE);
        refused(&near, Options { refine: MAX_REFINE + 1, ..Options::new(0.25) }, "`refine`");
        refused(&near, Options { gaps: MAX_REFINE + 1, ..Options::new(0.25) }, "`gaps`");
        refused(&near, Options { adapt: MAX_REFINE + 1, ..Options::new(0.25) }, "`adapt`");
        let cell = 2f64.powi(-17);
        let small = block([3.0 * cell, 2.0 * cell, cell]);
        let far: Vec<[f64; 3]> = small.points().iter().map(|x| x.map(|c| c + 2f64.powi(29))).collect();
        let far = BoundarySurface::new(&far, small.triangles(), small.tri_face(), &SurfaceOptions::default()).unwrap();
        refused(&far, Options { refine: 4, gaps: 0, ..Options::new(cell) }, "resolution");
        refused(&far, Options { refine: 2, adapt: 2, gaps: 0, ..Options::new(cell) }, "resolution");
        // Three levels are resolved there.
        let options = Options { refine: 3, gaps: 0, ..Options::new(cell) };
        assert!(solve(&far, &STEEL, &supports, &loads, &options, &Limits::default()).is_ok());
    }

    /// A bar through the face between two cells is one piece of material wherever the part
    /// lies: 10⁸ cells from the origin, what a distance in that face is taken to round by is a
    /// few of the numbers there are at that coordinate, far less than the bar is wide. Taken
    /// as a fraction of the coordinate it hid the bar's own edges, and the bar was cut in two.
    #[test]
    fn material_through_a_face_far_from_the_origin_is_one_piece() {
        let (supports, loads) = pulled();
        let bar = block([2.0, 0.05, 0.05]);
        let far: Vec<[f64; 3]> = bar.points().iter().map(|x| [x[0] + 1e8, x[1] + 0.2, x[2] + 0.2]).collect();
        let far = BoundarySurface::new(&far, bar.triangles(), bar.tri_face(), &SurfaceOptions::default()).unwrap();
        // The grid's planes across y and z pass a fifth of a cell from the bar.
        let options = Options { degree: 2, offset: [0.0, 0.2, 0.2], ..Options::new(1.0) };
        let solution = solve(&far, &STEEL, &supports, &loads, &options, &Limits::default()).unwrap();
        let stats = &solution.stats;
        assert_eq!(stats.cut_cells, 2, "{stats:?}");
        assert!(!stats.joined && stats.separated == 0 && stats.split_cells == 0, "{stats:?}");
        let force = STRESS * 0.05 * 0.05;
        let reaction = solution.reactions.iter().find(|r| r.face == 0).unwrap().force[0];
        assert!((reaction + force).abs() < 1e-6 * force, "{reaction} against {force}");
    }

    /// The cells [`finest_cell`] foresees are those the solve divides to, at the limit as well.
    #[test]
    fn the_finest_cell_is_the_one_the_solve_divides_to() {
        // A prism of 48 sides about the z axis, whose facets turn by one over its radius: cells
        // of 1 are divided where the radius is below 1 / limit.
        let prism = |radius: f64| {
            let sides = 48;
            let mut points = vec![[0.0, 0.0, 0.0], [0.0, 0.0, 2.0]];
            for i in 0..sides {
                let angle = 2.0 * std::f64::consts::PI * f64::from(i) / f64::from(sides);
                points.push([radius * libm::cos(angle), radius * libm::sin(angle), 0.0]);
                points.push([radius * libm::cos(angle), radius * libm::sin(angle), 2.0]);
            }
            let (mut triangles, mut tags) = (Vec::new(), Vec::new());
            for i in 0..sides {
                let (a, b) = (2 + 2 * i, 2 + 2 * ((i + 1) % sides));
                triangles.extend([[0, b, a], [1, a + 1, b + 1], [a, b, b + 1], [a, b + 1, a + 1]]);
                tags.extend([0, 1, 2, 2]);
            }
            BoundarySurface::new(&points, &triangles, &tags, &SurfaceOptions::default()).unwrap()
        };
        let plain = Options { refine: 1, ..Options::new(1.0) };
        let at = 1.0 / (plain.turn_limit() * (1.0 + AT_LIMIT));
        // The grid shifted so that, at that radius, the corner at angle 0 (twice the radius
        // from the grid's corner) is a quarter of a snap from a plane of the half cells: the
        // solve moves it onto that plane, and the facets beside it turn a little more.
        let offset = 8.0 + 0.25 * grid::SNAP - 2.0 * at;
        let options = Options { offset: [offset, 0.0, 0.0], ..plain };
        let mut sizes = BTreeSet::new();
        for scale in [0.9, 1.0 - 1e-7, 1.0 - 1e-12, 1.0, 1.0 + 1e-12, 1.0 + 1e-7, 1.1] {
            let surface = prism(at * scale);
            if scale == 1.0 {
                let (_, moved) = on_grid(&surface, &options).unwrap();
                assert!(moved.iter().flatten().any(|c| c[0] != at && (c[0] - at).abs() < 1e-9), "nothing is moved");
            }
            let foreseen = finest_cell(&surface, &options).unwrap();
            let none = BTreeSet::new();
            let body = prepare(
                &surface,
                &STEEL,
                &STEEL.lame().unwrap(),
                &[],
                &[],
                &options,
                &Limits::default(),
                options.fictitious,
                None,
                &Round::default(),
                Some(&none),
            )
            .unwrap();
            assert_eq!(foreseen, body.smallest_cell(), "radius {}", at * scale);
            sizes.insert(foreseen.to_bits());
        }
        // Cells whole on the one side of the limit and halved on the other.
        assert_eq!(sizes.len(), 2, "{sizes:?}");
    }

    /// Boxes, each from a corner with a size, in one surface: the faces of the i-th are tagged
    /// from 6 i on as [`block`] tags them. Only points that are the same are welded.
    pub(crate) fn blocks(boxes: &[([f64; 3], [f64; 3])]) -> BoundarySurface {
        let (mut points, mut triangles, mut tags) = (Vec::new(), Vec::new(), Vec::new());
        for (index, (lo, size)) in boxes.iter().enumerate() {
            let (corners, faces, face_tags) = block_of(*size);
            let first = points.len() as u32;
            points.extend(corners.iter().map(|x| [x[0] + lo[0], x[1] + lo[1], x[2] + lo[2]]));
            triangles.extend(faces.iter().map(|t| t.map(|v| v + first)));
            tags.extend(face_tags.iter().map(|tag| tag + 6 * index as u32));
        }
        BoundarySurface::new(&points, &triangles, &tags, &SurfaceOptions { weld_tolerance: 0.0, ..SurfaceOptions::default() }).unwrap()
    }

    /// A support or a load on a piece of surface that was put with an island on a guess is
    /// refused: it would act on material the piece may not bound. Two plates in one cell, each
    /// held at one end and pulled at the other, and on the cell's lowest plane a wafer thinner
    /// than the grid tells from that plane, whose faces no point behind them places. With the
    /// wafer left free the plates are solved, each carrying its own load; with a support or a
    /// load on the wafer's lower face the step is refused. (Its upper face is moved onto the
    /// same plane and faces the other way, so no cell holds it, which is refused as well.)
    /// Beside one plate alone the cell has one piece of material, of which the wafer's face
    /// bounds none: the same refusal.
    #[test]
    fn a_support_on_a_face_that_nothing_places_is_refused() {
        let plates = [([0.3, 0.1, 0.1], [0.1, 0.8, 0.8]), ([0.6, 0.1, 0.1], [0.3, 0.8, 0.8])];
        let wafer = ([0.0, 0.2, 0.2], [5e-13, 0.6, 0.6]);
        let held = [Support { face: 2, fixed: [true; 3], value: [0.0; 3] }, Support { face: 8, fixed: [true; 3], value: [0.0; 3] }];
        let pulled = [Load::Traction { face: 3, traction: [0.0, STRESS, 0.0] }, Load::Traction { face: 9, traction: [0.0, STRESS, 0.0] }];
        let options = Options { degree: 2, offset: [0.0, 0.1, 0.1], ..Options::new(1.0) };
        let run =
            |surface: &BoundarySurface, supports: &[Support], loads: &[Load]| solve(surface, &STEEL, supports, loads, &options, &Limits::default());
        let with_wafer = blocks(&[plates[0], plates[1], wafer]);
        let free = run(&with_wafer, &held, &pulled).unwrap();
        assert_eq!((free.stats.cut_cells, free.stats.split_cells), (1, 1), "{:?}", free.stats);
        assert!(free.stats.unplaced_pieces > 0, "{:?}", free.stats);
        for (face, area) in [(2, 0.1 * 0.8), (8, 0.3 * 0.8)] {
            let reaction = free.reactions.iter().find(|r| r.face == face).unwrap().force[1];
            assert!((reaction + STRESS * area).abs() < 1e-9 * STRESS * area, "face {face}: {reaction} against {}", STRESS * area);
        }
        // The wafer's lower face, in the grid's plane, and its upper face.
        for (face, reason) in [
            (12, "limit reached: face 12 is supported or loaded on a piece of surface that bounds no material"),
            (13, "invalid input: a part of face 13, which carries a support or a load, is held by no cell"),
        ] {
            let mut supports = held.to_vec();
            supports.push(Support { face, fixed: [true; 3], value: [0.0; 3] });
            let mut loads = pulled.to_vec();
            loads.push(Load::Pressure { face, pressure: STRESS });
            for refused in [run(&with_wafer, &supports, &pulled), run(&with_wafer, &held, &loads)] {
                assert!(matches!(&refused, Err(error) if error.to_string().starts_with(reason)), "{refused:?}");
            }
        }
        // A bond would not find the face that no cell holds either: a body with a bond on it
        // is refused as it is put on its grid, and one with a bond on another face is not.
        let on_grid = |bonded: &[u32]| {
            let (round, bonded) = (Round::default(), bonded.iter().copied().collect::<BTreeSet<u32>>());
            prepare(
                &with_wafer,
                &STEEL,
                &STEEL.lame().unwrap(),
                &held,
                &pulled,
                &options,
                &Limits::default(),
                options.fictitious,
                None,
                &round,
                Some(&bonded),
            )
            .map(|body| body.stats.unknowns)
        };
        let refused = on_grid(&[13]);
        assert!(
            matches!(&refused, Err(error) if error.to_string().starts_with("invalid input: a part of face 13, which a bond names, is held by no cell")),
            "{refused:?}"
        );
        assert_eq!(on_grid(&[12]).unwrap(), free.stats.unknowns);
        // The thick plate alone with the wafer: its faces are tagged from 0, the wafer's from 6.
        let alone = blocks(&[plates[1], wafer]);
        let (held, pulled) = ([Support { face: 2, fixed: [true; 3], value: [0.0; 3] }], [Load::Traction { face: 3, traction: [0.0, STRESS, 0.0] }]);
        let free = run(&alone, &held, &pulled).unwrap();
        assert_eq!((free.stats.cut_cells, free.stats.split_cells), (1, 0), "{:?}", free.stats);
        assert!(free.stats.unplaced_pieces > 0, "{:?}", free.stats);
        let reaction = free.reactions.iter().find(|r| r.face == 2).unwrap().force[1];
        assert!((reaction + STRESS * 0.3 * 0.8).abs() < 1e-9 * STRESS * 0.3 * 0.8, "{reaction}");
        let reason = "limit reached: face 6 is supported or loaded on a piece of surface that bounds no material";
        let mut supports = held.to_vec();
        supports.push(Support { face: 6, fixed: [true; 3], value: [0.0; 3] });
        let mut loads = pulled.to_vec();
        loads.push(Load::Pressure { face: 6, pressure: STRESS });
        for refused in [run(&alone, &supports, &pulled), run(&alone, &held, &loads)] {
            assert!(matches!(&refused, Err(error) if error.to_string().starts_with(reason)), "{refused:?}");
        }
    }

    /// What the separate pieces of material keep in all cut cells together has a cap
    /// ([`ISLAND_NUMBERS`]): two plates side by side through three cells are two pieces in
    /// each, so each cell keeps a set of moments beyond its first, 5³ numbers at degree 2.
    /// With room for all three sets the step is solved, and to the same bits as with all the
    /// room there is, though its cells are then integrated one at a time; with less it is
    /// refused, after as many cells as it takes to tell and no more. The cells a solve takes
    /// from the one before count as those it integrates.
    #[test]
    fn the_moments_of_separate_pieces_have_a_cap_for_all_cells() {
        let plates = blocks(&[([0.3, 0.1, 0.1], [0.1, 2.8, 0.8]), ([0.6, 0.1, 0.1], [0.3, 2.8, 0.8])]);
        let held = [Support { face: 2, fixed: [true; 3], value: [0.0; 3] }, Support { face: 8, fixed: [true; 3], value: [0.0; 3] }];
        let pulled = [Load::Traction { face: 3, traction: [0.0, STRESS, 0.0] }, Load::Traction { face: 9, traction: [0.0, STRESS, 0.0] }];
        let options = Options { degree: 2, offset: [0.0, 0.1, 0.1], ..Options::new(1.0) };
        let run = |island_numbers: Option<usize>| {
            let round = Round { island_numbers, ..Round::default() };
            solve_marked(&plates, &STEEL, &held, &pulled, &options, &Limits::default(), None, &round).map(|(solution, _)| solution)
        };
        let all = run(None).unwrap();
        assert_eq!((all.stats.cut_cells, all.stats.split_cells), (3, 3), "{:?}", all.stats);
        let fitting = run(Some(3 * 125)).unwrap();
        assert_eq!(fitting.strain_energy.to_bits(), all.strain_energy.to_bits());
        assert_eq!(fitting.stats.unknowns, all.stats.unknowns);
        for (room, kept) in [(3 * 125 - 1, 3 * 125), (125, 2 * 125), (0, 125)] {
            let refused = run(Some(room));
            let reason =
                format!("limit reached: the separate pieces of material in the cells would keep {kept} numbers or more; there is room for {room} ");
            assert!(matches!(&refused, Err(error) if error.to_string().starts_with(&reason)), "{refused:?}");
        }
        // A solve that takes all its cut cells from the one before integrates none, and is
        // refused by what those keep.
        let before = Round { island_numbers: Some(3 * 125), ..Round::default() };
        solve_marked(&plates, &STEEL, &held, &pulled, &options, &Limits::default(), None, &before).unwrap();
        let taken = Round { island_numbers: Some(0), cuts: before.cuts, ..Round::default() };
        let refused = solve_marked(&plates, &STEEL, &held, &pulled, &options, &Limits::default(), None, &taken).map(|(solution, _)| solution);
        let reason = "limit reached: the separate pieces of material in the cells would keep 375 numbers or more; there is room for 0 ";
        assert!(matches!(&refused, Err(error) if error.to_string().starts_with(reason)), "{refused:?}");
        // The pieces not told apart keep none.
        let joined = Round { island_numbers: Some(0), ..Round::default() };
        let options = Options { separate: false, ..options };
        assert!(solve_marked(&plates, &STEEL, &held, &pulled, &options, &Limits::default(), None, &joined).is_ok());

        assert_eq!(run_of([0, 0, 0].into_iter(), 0), 3);
        assert_eq!(run_of([5, 5, 5].into_iter(), 0), 1);
        assert_eq!(run_of([5, 5, 5].into_iter(), 10), 2);
        assert_eq!(run_of([5, 0, 6].into_iter(), 5), 2);
        // A first cell that may not fit is counted before the cells after it are integrated,
        // though they could keep nothing.
        assert_eq!(run_of([5, 0, 0].into_iter(), 3), 1);
        assert_eq!(run_of([0, 0, 5, 0].into_iter(), 3), 2);
        assert_eq!(run_of(std::iter::empty(), 10), 0);
    }

    /// A point on the plane between two cells is read in the cell whose material reaches it.
    /// A bar with a step at x = 1, the plane between its two cells: left of it the bar spans y
    /// from 0.1 to 0.7 and fills 0.6 of its cell, right of it a sixth of that height, at the
    /// top or at the bottom, and fills 0.1. The end face of the thick part lies in the plane:
    /// the left cell's material ends in it, and the right cell holds its points as well and
    /// has no material near them. So for the points of that face on an edge and at a corner of
    /// the part, where the inside test alone puts a point outside when the face it is on looks
    /// up (the thick part's top, with the thin part at the bottom).
    #[test]
    fn a_point_on_the_plane_between_two_cells_is_read_where_its_material_is() {
        // The outline in x and y, counter-clockwise, drawn out from z = 0 to 1: the side over
        // its i-th edge carries the tag i. The ends are fans from the corner `apex`.
        let bar = |outline: [[f64; 2]; 6], apex: u32| {
            let n = outline.len() as u32;
            let points: Vec<[f64; 3]> = [0.0, 1.0].iter().flat_map(|z| outline.iter().map(move |p| [p[0], p[1], *z])).collect();
            let (mut triangles, mut tags) = (Vec::new(), Vec::new());
            for i in 0..n {
                let j = (i + 1) % n;
                triangles.extend([[i, j, j + n], [i, j + n, i + n]]);
                tags.extend([i; 2]);
            }
            for i in 1..n - 1 {
                let [a, b, c] = [apex, (apex + i) % n, (apex + i + 1) % n];
                triangles.extend([[a, c, b], [a + n, b + n, c + n]]);
                tags.extend([n, n + 1]);
            }
            BoundarySurface::new(&points, &triangles, &tags, &SurfaceOptions::default()).unwrap()
        };
        let (thick, thin) = (0.6, 0.1);
        // The thin part at the top, and at the bottom: the apex of the fans, the edge under the
        // face at x = 2, a height at which the bar goes on through the plane, and the height
        // of the edge of the end face that is an edge of the part.
        let cases = [
            ([[0.0, 0.1], [1.0, 0.1], [1.0, 0.6], [2.0, 0.6], [2.0, 0.7], [0.0, 0.7]], 5, 3, 0.65, 0.1),
            ([[0.0, 0.1], [2.0, 0.1], [2.0, 0.2], [1.0, 0.2], [1.0, 0.7], [0.0, 0.7]], 0, 1, 0.15, 0.7),
        ];
        for (outline, apex, pulled, through, edge) in cases {
            let supports = [Support { face: 5, fixed: [true; 3], value: [0.0; 3] }];
            let loads = [Load::Traction { face: pulled, traction: [STRESS, 0.0, 0.0] }];
            let options = Options { degree: 2, ..Options::new(1.0) };
            let solution = solve(&bar(outline, apex), &STEEL, &supports, &loads, &options, &Limits::default()).unwrap();
            assert_eq!((solution.stats.cut_cells, solution.stats.inside_cells), (2, 0), "{:?}", solution.stats);
            let fraction = |x: [f64; 3]| solution.material_fraction(x).unwrap();
            assert!((fraction([0.5, 0.4, 0.5]) - thick).abs() < 1e-9 && (fraction([1.5, through, 0.5]) - thin).abs() < 1e-9);
            // On the plane and within what counts as on it, from either side.
            for x in [1.0 - 1e-9, 1.0, 1.0 + 1e-9] {
                let at = fraction([x, 0.4, 0.5]);
                assert!((at - thick).abs() < 1e-9, "x = {x}: read in a cell that is {at} full");
            }
            // In the face, on its edge with the bar's top or underside, on its edges with the
            // bar's two ends (z = 0 and 1, planes of the grid too) and at its corners.
            for y in [0.4, edge] {
                for z in [0.0, 0.5, 1.0] {
                    let at = fraction([1.0, y, z]);
                    assert!((at - thick).abs() < 1e-9, "(1, {y}, {z}): read in a cell that is {at} full");
                }
            }
            // Where the bar goes on through the plane both cells' material reaches the point,
            // and it is read in the cell its position names first, the right one.
            let at = fraction([1.0, through, 0.5]);
            assert!((at - thin).abs() < 1e-9, "{at}");
            // A point in neither's material is read as it was: in the first cell that holds it.
            let at = fraction([1.0 + 1e-9, 1.0, 0.5]);
            assert!((at - thin).abs() < 1e-9, "{at}");
        }
    }

    /// The limit of the unknowns holds for the cells a division makes before any of them is
    /// integrated: 3 × 2 × 1 cells of degree 2, each divided once, have 13 × 9 × 5 functions.
    #[test]
    fn the_unknowns_of_divided_cells_are_limited_before_they_are_integrated() {
        let (supports, loads) = pulled();
        let whole: Marker = &|level, _, _| level == 0;
        let options = Options { degree: 2, refine: 1, ..Options::new(0.25) };
        let run = |max_dofs: usize| {
            let limits = Limits { max_dofs, ..Limits::default() };
            solve_marked(&block(SIZE), &STEEL, &supports, &loads, &options, &limits, Some(whole), &Round::default())
                .map(|(solution, _)| solution.stats.unknowns)
        };
        let unknowns = 3 * 13 * 9 * 5;
        assert_eq!(run(unknowns).unwrap(), unknowns);
        // The grid's own cells would fit (3 × 7 × 5 × 3 unknowns): it is the divided ones that
        // do not.
        for max_dofs in [unknowns - 1, 1000] {
            let result = run(max_dofs);
            assert!(matches!(&result, Err(Error::Limit(message)) if message.contains("unknowns or more")), "{max_dofs}: {result:?}");
        }
    }

    /// A round that takes the cut cells it leaves as they are from the round before gives the
    /// bits of one that integrates them again: a block bent by a force across its end, every
    /// cell cut.
    #[test]
    fn a_round_that_keeps_its_cut_cells_gives_the_bits_of_one_that_integrates_them_again() {
        let supports = [Support { face: 0, fixed: [true; 3], value: [0.0; 3] }];
        let loads = [Load::Traction { face: 1, traction: [0.0, 0.0, STRESS] }];
        let options = Options { degree: 2, adapt: 2, offset: [0.31, 0.62, 0.13], ..Options::new(0.25) };
        let run = |again: bool| {
            let solution = solve_rounds(&block(SIZE), &STEEL, &supports, &loads, &options, &Limits::default(), again).unwrap();
            assert!(solution.stats.rounds >= 1, "{:?}", solution.stats);
            let mut bits = vec![solution.strain_energy.to_bits(), solution.stats.unknowns as u64];
            for x in [[0.1, 0.2, 0.1], [0.7, 0.4, 0.2], [0.0, 0.0, 0.0]] {
                bits.extend(solution.displacement(x).unwrap().map(f64::to_bits));
                bits.extend(solution.stress(x).unwrap().map(f64::to_bits));
            }
            bits
        };
        assert_eq!(run(false), run(true));
    }

    /// A round's indicator counts every function that the degree below lacks. In the trunk
    /// space of degree 4 that is also the mode (2, 2, 0), which has no index of that degree: a
    /// cell whose solution is that mode alone has all its strain energy in the indicator, as
    /// one of the mode (4, 0, 0) has, and one of the mode (2, 0, 0), which degree 3 has, none.
    #[test]
    fn the_indicator_counts_the_trunk_modes_the_degree_below_lacks() {
        let p = 4;
        let shapes = Shapes::new(p, local_modes(p, true)).unwrap();
        let lame = Lame { lambda: 1.2, mu: 0.8 };
        let k = cell::stiffness(&shapes, 0.5, &cell::integrate(&shapes, &cell::whole(p)).inside, &lame, &mut Scratch::default());
        let top = top_modes(&shapes.modes, p, true);
        let at = |mode: [u8; 3]| 3 * shapes.modes.iter().position(|other| *other == mode).unwrap();
        let of = |mode: [u8; 3]| {
            let mut local = vec![0.0; 3 * shapes.len()];
            local[at(mode)] = 1.0;
            element_energies(&k, &local, &top)
        };
        for mode in [[2, 2, 0], [0, 2, 2], [2, 2, 1], [4, 0, 0]] {
            let (energy, indicator) = of(mode);
            assert!(energy > 0.0 && indicator == energy, "{mode:?}: {indicator} of {energy}");
        }
        for mode in [[2, 0, 0], [3, 1, 0], [1, 1, 1]] {
            let (energy, indicator) = of(mode);
            assert!(energy > 0.0 && indicator == 0.0, "{mode:?}: {indicator} of {energy}");
        }
        // With a lower mode beside one of the highest, the indicator is what the highest alone
        // carries, without what the two carry together, and the whole energy where that is
        // less: the lower mode sized to take the most from it.
        let (high, low) = (at([4, 0, 0]), at([2, 0, 0]));
        let n = 3 * shapes.len();
        let (own, shared, lower) = (k[high * n + high], k[high * n + low], k[low * n + low]);
        assert!(shared != 0.0 && own > 0.0 && lower > 0.0, "{own}, {shared}, {lower}");
        let with = |amount: f64| {
            let mut local = vec![0.0; n];
            (local[high], local[low]) = (1.0, amount);
            element_energies(&k, &local, &top)
        };
        let (energy, indicator) = with(shared.signum());
        assert!(energy > 0.5 * own && indicator == 0.5 * own, "{indicator} of {energy}, {own}");
        let (energy, indicator) = with(-shared / lower);
        assert!(energy > 0.0 && energy < 0.5 * own && indicator == energy, "{indicator} of {energy}, {own}");
        // At degree 1 every mode counts.
        assert!(top_modes(&local_modes(1, true), 1, true).iter().all(|top| *top));
    }
}
