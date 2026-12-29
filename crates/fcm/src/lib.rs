//! FieldCraft's finite cell solver: a linear static step solved on a background grid, with no
//! body-fitted mesh of the part.
//!
//! The finite cell method (J. Parvizian, A. Düster, E. Rank, *Finite cell method: h- and
//! p-extension for embedded domain problems in solid mechanics*, Comput. Mech. 41(1):121–133,
//! 2007; A. Düster, J. Parvizian, Z. Yang, E. Rank, *The finite cell method for three-dimensional
//! problems of solid mechanics*, Comput. Methods Appl. Mech. Engrg. 197(45–48):3768–3782, 2008)
//! embeds the part in a Cartesian grid of cells, puts higher-order shape functions on every cell
//! that holds material, and integrates the weak form over the part only. The grid needs to know
//! one thing about the geometry: whether a point is inside. Short edges, sliver faces and small
//! fillets, which stop a body-fitted mesher, are only places where the answer changes.
//!
//! The pipeline, for one closed face-tagged triangle surface:
//! 1. **Grid** ([`grid`]): a Cartesian grid over the surface's bounding box. Each surface
//!    triangle is cut into pieces, one cell each; a cell a triangle reaches into is *cut*, which
//!    exact predicates decide, and any other is inside or outside by its centre ([`inside`]: the
//!    winding number with exact predicates).
//! 2. **Refinement** ([`Options::refine`], off by default): a cut cell across which the surface
//!    turns more than its degree resolves is divided into eight, with the cells across its
//!    faces, level by level. The cells of all levels carry one conforming basis by the
//!    multi-level hp method: a divided cell stays and its children are laid over it, the finer
//!    functions vanish on the boundary of the cells that are divided, and a function a divided
//!    cell's children can represent is handed down to them, so there are no hanging nodes to
//!    constrain (N. Zander, T. Bog, S. Kollmannsberger, D. Schillinger, E. Rank, *Multi-level
//!    hp-adaptivity: high-order mesh adaptivity without the difficulties of constraining hanging
//!    nodes*, Comput. Mech. 55(3):499–517, 2015). Every cell that is not divided is integrated
//!    like a cell of the grid, in its own shape functions; the functions of the cells above it
//!    are combinations of those. The degree is the same on every level.
//!    [`Stats::turning_cells`] counts the cut cells the levels ran out on.
//! 3. **Basis** ([`legendre`]): the tensor product of integrated Legendre polynomials of degree
//!    p on every cell, or its trunk space ([`Options::basis`]). Modes on a shared vertex, edge
//!    or face of the cells of a level are one unknown.
//! 4. **Cut cells** (`exact.rs`, [`grid`]): the material in a cut cell is a polyhedron, and
//!    its Legendre moments are integrated from the surface's triangles in the cell by the
//!    divergence theorem: exactly for the triangulated body, to rounding, with no quadrature
//!    point inside the cell. A cell that this does not decide with certainty (its highest corner
//!    on the surface, a volume that comes out below nothing or above the cell's, pieces of
//!    material that cannot be told apart, or a triangle that owns no piece of the cell and
//!    adds to its sums) is integrated by quadrature instead, one axis at a time, split where
//!    the surface and its edges cross, with an octree where the surface is curved, of depth
//!    [`Options::depth`] less the cell's level ([`Stats::exact_cells`] counts the others,
//!    [`Stats::depth_limited_cells`] the cells whose
//!    octree stopped at its depth with the surface still curved). The volume outside the part
//!    is weighted with [`Options::fictitious`]. Every cell matrix follows from the moments by
//!    sum factorisation.
//! 5. **Islands** ([`Options::separate`], `islands.rs`): a cell that holds material in separate
//!    pieces (the two flanges at the open corner of a sheet metal part, the two sides of a slit)
//!    carries shape functions of its own for each piece, and two cells share the functions of
//!    the face between them only where material goes on through it. One polynomial a cell
//!    would join the pieces: the gap would be welded shut wherever a cell reaches across it.
//!    Where a gap ends, the cell at its root still holds the two sides together over its own
//!    length, so the cells whose functions do that are divided ([`Options::gaps`]).
//! 6. **Supports and loads**: prescribed displacement components of a face, imposed weakly by
//!    Nitsche's method on the face's own triangles, with the stabilisation parameter of each
//!    cell from that cell's eigenvalue problem (no penalty number to choose), and checked by a
//!    factorization to exceed the eigenvalue. Pressures, tractions and forces are integrated
//!    over the face's triangles, gravity over the material of every cell.
//! 7. **Solution** ([`Options::solver`]): assembled into [`fieldcraft_solver`]'s sparse matrix,
//!    ordered by its nested dissection of the cells and factored by its Cholesky. A system
//!    whose factor would not fit is iterated on instead: the unknowns every element has to
//!    itself are taken out (`condense.rs`), and the others are found by conjugate gradients
//!    with an additive Schwarz preconditioner of two levels (`schwarz.rs`), stopped by an
//!    estimate of the error in the energy norm (`iterative.rs`). Displacement and stress are
//!    evaluated anywhere in the part from the cell's polynomial.
//! 8. **Rounds that follow the solution** ([`Options::adapt`], off by default): the cells the
//!    solution is least resolved in are divided as well, in rounds of solving and dividing. The
//!    indicator is the strain energy of what the functions of the highest degree alone carry in
//!    a cell (B. Szabó, I. Babuška, *Finite Element Analysis*, Wiley 1991), or the cell's whole
//!    strain energy where that is less, and at degree 1. The cells that carry a fixed share of
//!    its sum are divided (W. Dörfler, *A convergent adaptive algorithm for Poisson's
//!    equation*, SIAM J. Numer. Anal. 33(3):1106–1124, 1996). The rounds end when those asked
//!    for are done, when one moves the solution by no more than [`Options::settle`], when no
//!    cell is left to divide, or when one would be too large or could not be solved.
//! 9. **Several bodies** ([`solve_assembly`], `bonds.rs`): each on a grid of its own, and
//!    joined where the faces a [`Bond`] names touch, by Nitsche's method for an interface over
//!    the area the two faces share: bonded, or sliding on each other without friction
//!    ([`Grip`]); one system for them all.
//!
//! This is a first version: linear elastic, isotropic, static, and bodies that are bonded,
//! slide on each other, or are apart (they do not part where they are joined, and there is no
//! friction). Thin sheet is costly:
//! every cell carries the full degree through the thickness, where a plate needs two, and
//! cells many sheet thicknesses across resolve a plate's bending slowly. Its accuracy is
//! bounded by the tessellation of curved faces, by the fictitious stiffness, which shows in the
//! stress of a cell that holds very little material, and by the grid: on cells as large as a
//! hole's radius the stress at the hole still moves by ± 3 % with the position of the grid at
//! degree 5 (`tests/hole.rs`), unless the cells are refined there ([`Options::refine`]). That
//! refinement follows the curvature of the surface and does not look at the solution: a stress
//! that peaks at a sharp re-entrant edge or where a support ends is refined towards only by
//! the rounds that follow the solution ([`Options::adapt`]), which follow its energy and not
//! its peaks. Either divides a cell along all three axes, also where a plate or an extrusion
//! would need it along two. The stress is the derivative of the cell's polynomial and
//! is least accurate on the boundary of the part, most of all where a supported face ends. In a
//! cell that holds little material that polynomial is fitted to very little, and its stress is
//! the least accurate there is: [`Solution::material_fraction`] tells how full the cell at a
//! point is. The unknowns of such a cell are determined by little material, which costs
//! conditioning and not accuracy elsewhere. The part is known by the triangles of its surface
//! alone, so cells as small as the facets of a curved face see the facets: the surface is to be
//! triangulated more finely than the smallest cell (the bracket of `tests/bracket.rs` is, to a
//! two-hundredth of it). A factor's memory grows quickly with the degree and with the size of
//! the system; one whose factor does not fit is iterated on ([`Options::solver`]), which takes
//! more steps where a wall is many times thinner than its cells and where cells are divided,
//! and saves nothing at degree 1.
//! The matrix itself is held whole either way: the caps in [`solve()`] refuse a model that
//! would not fit.
//! [`Solution::change_from`] compares two solutions as an indicator of convergence.
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]
// Matrix kernels read as the textbook formulas with index loops.
#![allow(clippy::needless_range_loop)]

mod bonds;
mod cell;
mod condense;
mod dense;
mod exact;
mod gauss;
mod grid;
mod inside;
mod islands;
mod iterative;
mod legendre;
mod moments;
mod packed;
mod reach;
mod refine;
mod schwarz;
mod solve;
mod space;

pub use bonds::{
    Assembly, Bond, MAX_BONDS, MAX_PARTS, MAX_TOUCH_LOOKS, MAX_TOUCHES, Part, Touch, TouchBudget, solve_assembly, touching, touching_shared,
};
pub use cell::{Curved, Grip};
pub use grid::{MAX_DEPTH, MAX_REFINE};
pub use iterative::{STOP_WINDOW, step_bound};
pub use legendre::MAX_DEGREE;
pub use solve::{Basis, Change, Load, Material, Options, Reaction, Solution, Solver, Stats, Support, finest_cell, solve};

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum Error {
    #[error("invalid input: {0}")]
    Invalid(String),
    #[error("limit reached: {0}")]
    Limit(String),
    /// The stiffness is singular to working precision.
    #[error("{0}")]
    Singular(String),
    /// A broken internal invariant (a bug), reported instead of a panic.
    #[error("internal error: {0}")]
    Internal(String),
    #[error(transparent)]
    Surface(#[from] fieldcraft_mesh::Error),
    #[error(transparent)]
    Solver(#[from] fieldcraft_solver::Error),
}

impl Error {
    /// The refusal of a system that is singular to working precision; `found` says where that
    /// showed.
    pub(crate) fn singular(found: &str) -> Error {
        Error::Singular(format!(
            "the stiffness is singular to working precision ({found}): the supports leave a rigid motion of the part free, or a cell holds so little material that the fictitious stiffness no longer determines its unknowns"
        ))
    }
}

impl Error {
    /// The stop of a command that was cancelled, as the solver crate reports it.
    pub(crate) fn cancelled() -> Error {
        Error::Solver(fieldcraft_solver::Error::Model(fieldcraft_model::Error::Cancelled))
    }

    /// Whether the solve stopped because its command was cancelled.
    pub fn is_cancelled(&self) -> bool {
        matches!(self, Error::Solver(fieldcraft_solver::Error::Model(fieldcraft_model::Error::Cancelled)))
    }

    /// `Err` of [`Error::cancelled`] once this thread's command was cancelled.
    pub(crate) fn check() -> Result<()> {
        fieldcraft_model::progress::check().map_err(|_| Error::cancelled())
    }
}

pub type Result<T> = std::result::Result<T, Error>;
