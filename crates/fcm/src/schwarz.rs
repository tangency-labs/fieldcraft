//! What the iteration is preconditioned with ([`crate::iterative`]): an additive Schwarz
//! method of two levels.
//!
//! The approximate inverse of the stiffness K is the sum of exact inverses on overlapping
//! parts of the unknowns (A. Toselli, O. Widlund, *Domain Decomposition Methods: Algorithms
//! and Theory*, Springer 2005, chapters 2 and 3),
//!
//! M⁻¹ = R₀ᵀ K₀⁻¹ R₀ + Σ Rᵀ (R K Rᵀ)⁻¹ R,  K₀ = R₀ K R₀ᵀ,
//!
//! each R picking the unknowns of its part. Every term is symmetric and positive
//! semi-definite and every unknown is in a part, so M⁻¹ is symmetric and positive definite,
//! which is all the conjugate gradients ask of it; how well the parts are chosen decides
//! how many rounds they take, not what they converge to.
//!
//! **The coarse level** (index 0) is the linear functions of every level of the grid: the
//! trilinear finite elements of the refined grid. The basis is hierarchic ([`crate::space`]),
//! so they are a subset of the unknowns and their matrix a part of K, which is factored
//! ([`Factor`]). They carry what is smooth over many cells across the part in one step.
//!
//! **The local level** is one block for every vertex of the grid: the functions that reach no
//! element but those around it, which are the vertex's own linear function and those of the
//! edges and faces that meet there. Each block's matrix is factored densely ([`packed`]), with
//! the tolerance of the sparse factorization ([`PIVOT_TOLERANCE`]).
//! These are the vertex patches of the additive Schwarz methods for high degree
//! (L. F. Pavarino, *Additive Schwarz methods for the p-version finite element method*, Numer.
//! Math. 66:493–515, 1993).
//!
//! The vertices are not read from the grid but from what the functions reach ([`patches`]):
//! a block is a set of at most [`AROUND`] elements that is all some function reaches and part
//! of no larger such set, with every function that reaches nothing outside it. On a grid
//! that no refinement and no gap touches those sets are the elements around the vertices; in
//! a body one cell thick they are the four elements around an edge through it, and so on. A
//! function that reaches more elements than that (one of a cell beside divided ones,
//! [`crate::refine`]) is in a block with all the functions of each element it reaches, and
//! every two elements that a joint couples ([`crate::bonds`]) are a block with the functions
//! of both.
//!
//! # Determinism
//! The blocks are solved on all threads and added into the result one by one in their order,
//! and the coarse level after them, so the result is the same on any number of threads.

use fieldcraft_parallel as parallel;
use fieldcraft_solver::cholesky::{Factor, FactorError, PIVOT_TOLERANCE};
use fieldcraft_solver::sparse::Csr;

use crate::condense::{self, is_own};
use crate::packed;
use crate::solve::factor_error;
use crate::{Error, Result};

/// The elements around a vertex of a grid: what a function may reach to be the middle of a
/// block ([`patches`]).
const AROUND: usize = 8;

/// Sets of elements a task of [`patches`] takes.
const GRAIN: usize = 64;

/// The elements each function reaches, rising, the functions one after another.
struct Reach {
    start: Vec<usize>,
    to: Vec<u32>,
}

impl Reach {
    /// For `modes` functions, from the functions of every element (`elements`). A function
    /// that is `own` to an element is left out of the system and reaches nothing here.
    fn new(modes: usize, elements: &[&[usize]], own: &[bool]) -> Reach {
        let kept = |mode: usize| mode < modes && !is_own(own, mode);
        let mut start = vec![0usize; modes + 1];
        for list in elements {
            for mode in list.iter().filter(|mode| kept(**mode)) {
                if let Some(count) = start.get_mut(mode + 1) {
                    *count += 1;
                }
            }
        }
        for mode in 0..modes {
            if let (Some(before), Some(count)) = (start.get(mode).copied(), start.get_mut(mode + 1)) {
                *count += before;
            }
        }
        let mut to = vec![0u32; start.last().copied().unwrap_or(0)];
        let mut next = start.clone();
        for (cell, list) in elements.iter().enumerate() {
            let Ok(cell) = u32::try_from(cell) else { break };
            for mode in list.iter().filter(|mode| kept(**mode)) {
                if let Some(at) = next.get_mut(*mode) {
                    if let Some(slot) = to.get_mut(*at) {
                        *slot = cell;
                    }
                    *at += 1;
                }
            }
        }
        Reach { start, to }
    }

    fn of(&self, mode: usize) -> &[u32] {
        match (self.start.get(mode), self.start.get(mode + 1)) {
            (Some(&from), Some(&to)) => self.to.get(from..to).unwrap_or_default(),
            _ => &[],
        }
    }
}

/// The functions of each block of the local level, rising, for a system of `modes` functions:
/// `elements` has the functions of every element and `coupled` those of every two elements a
/// joint couples; `own` says which functions were taken out of the system
/// ([`crate::condense`]) and are in no block. Every other function of a list is in one block
/// at least.
pub(crate) fn patches(modes: usize, elements: &[&[usize]], coupled: &[&[usize]], own: &[bool]) -> Vec<Vec<usize>> {
    let kept = |mode: &usize| *mode < modes && !is_own(own, *mode);
    let tidy = |mut found: Vec<usize>| {
        found.sort_unstable();
        found.dedup();
        found
    };
    // The functions of a list that are in the system, rising, each once.
    let kept_of = |found: &[usize]| tidy(found.iter().copied().filter(|mode| kept(mode)).collect());
    let reach = Reach::new(modes, elements, own);
    let list = |cell: u32| elements.get(cell as usize).copied().unwrap_or_default();
    // The sets of elements that are all a function reaches, of no more than a vertex has
    // around it: each once. (A function that is listed twice in an element reaches it twice
    // here, and is then no middle of a block.)
    let near = |mode: usize| (2..=AROUND).contains(&reach.of(mode).len()) && reach.of(mode).windows(2).all(|pair| pair[0] < pair[1]);
    let mut sets: Vec<&[u32]> = (0..modes).filter(|mode| near(*mode)).map(|mode| reach.of(mode)).collect();
    sets.sort_unstable();
    sets.dedup();
    let within = |small: &[u32], large: &[u32]| small.iter().all(|cell| large.binary_search(cell).is_ok());
    // A set that is not part of a larger one has a block: the functions that reach no element
    // outside it. A larger set is that of a function of any of the set's elements: of the
    // first.
    let around: Vec<Vec<usize>> = parallel::map_grained(sets.len(), GRAIN, |at| {
        let set = sets.get(at).copied().unwrap_or_default();
        let first = set.first().map(|cell| list(*cell)).unwrap_or_default();
        if first.iter().any(|mode| near(*mode) && reach.of(*mode).len() > set.len() && within(set, reach.of(*mode))) {
            return Vec::new();
        }
        let mut found = tidy(set.iter().flat_map(|cell| list(*cell)).copied().collect());
        found.retain(|mode| kept(mode) && within(reach.of(*mode), set));
        found
    });
    let mut blocks: Vec<Vec<usize>> = around.into_iter().filter(|found| !found.is_empty()).collect();
    // An element with a function no such block holds (one that reaches far, or an element
    // that shares nothing) is a block itself.
    let mut held = vec![false; modes];
    for mode in blocks.iter().flatten() {
        if let Some(flag) = held.get_mut(*mode) {
            *flag = true;
        }
    }
    for found in elements {
        if found.iter().any(|mode| kept(mode) && held.get(*mode) == Some(&false)) {
            blocks.push(kept_of(found));
        }
    }
    // And every two elements a joint couples.
    blocks.extend(coupled.iter().map(|found| kept_of(found)).filter(|found| !found.is_empty()));
    blocks
}

/// One block of the local level: its unknowns, rising, and the Cholesky factor of their
/// matrix ([`packed`]).
struct Block {
    unknowns: Vec<usize>,
    factor: Vec<f64>,
}

impl Block {
    /// The block of the functions `found` (rising, each once; three unknowns each) of
    /// `matrix`; refused as singular where its matrix is not positive definite.
    fn new(matrix: &Csr, found: &[usize]) -> Result<Block> {
        let unknowns: Vec<usize> = found.iter().flat_map(|mode| 3 * mode..3 * mode + 3).collect();
        let n = unknowns.len();
        let mut factor = Vec::new();
        factor.try_reserve_exact(packed::entries(n)).map_err(|_| no_memory())?;
        factor.resize(packed::entries(n), 0.0);
        for (i, unknown) in unknowns.iter().enumerate() {
            let (columns, values) = matrix.row(*unknown);
            // Both lists rise: one pass over them, up to the diagonal.
            let mut j = 0;
            for (column, value) in columns.iter().zip(values) {
                while unknowns.get(j).is_some_and(|unknown| unknown < column) {
                    j += 1;
                }
                if j > i {
                    break;
                }
                if unknowns.get(j) == Some(column)
                    && let Some(slot) = factor.get_mut(i * (i + 1) / 2 + j)
                {
                    *slot = *value;
                }
            }
        }
        if !packed::cholesky(&mut factor, n, PIVOT_TOLERANCE) {
            return Err(Error::singular("a block of the iteration's preconditioner"));
        }
        Ok(Block { unknowns, factor })
    }
}

fn no_memory() -> Error {
    Error::Limit("no memory for the blocks the iteration solves the cells in (use a larger cell size or a lower degree)".into())
}

/// What the two levels are made of.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(crate) struct Levels {
    /// The unknowns of the coarse level.
    pub coarse_unknowns: usize,
    /// The entries of its factor.
    pub coarse_entries: usize,
    /// The blocks of the local level.
    pub blocks: usize,
    /// The entries of their factors.
    pub block_entries: usize,
    /// The unknowns of the largest of them.
    pub largest_block: usize,
}

impl Levels {
    /// The entries of all the factors.
    pub(crate) fn entries(&self) -> usize {
        self.coarse_entries.saturating_add(self.block_entries)
    }

    /// The multiplications of one use ([`Schwarz::apply`]): two substitutions with every
    /// factor, a product an entry each.
    pub(crate) fn multiplications(&self) -> f64 {
        2.0 * (self.coarse_entries as f64 + self.block_entries as f64)
    }
}

/// The preconditioner of the module's head, for one matrix.
pub(crate) struct Schwarz {
    /// The unknowns of the coarse level, rising, and the factor of their matrix; none where
    /// no function is linear.
    coarse: Vec<usize>,
    factor: Option<Factor>,
    blocks: Vec<Block>,
    /// What each block answers, and what the coarse level does: kept from one use to the next.
    locals: Vec<Vec<f64>>,
    held: Vec<f64>,
    pub levels: Levels,
}

impl Schwarz {
    /// For the system of `matrix` on the functions that are not `own` to an element (three
    /// unknowns each; the others' rows and columns are left out). `linear` says which
    /// functions are of the coarse level, and `blocks` lists the functions of every block of
    /// the local level ([`patches`]). The factors of both levels may have `max_entries`
    /// entries together.
    ///
    /// Fails with [`Error::Limit`] where the factors would have more, and with
    /// [`Error::Singular`] where the matrix of a block or of the coarse level is not positive
    /// definite: a part of a positive definite matrix is one.
    pub(crate) fn new(matrix: &Csr, own: &[bool], linear: &[bool], blocks: &[Vec<usize>], max_entries: usize) -> Result<Schwarz> {
        // The blocks' memory, before any of it is taken.
        let block_entries = blocks.iter().fold(0usize, |sum, found| sum.saturating_add(packed::entries(3 * found.len())));
        let too_large = |entries: usize| {
            Error::Limit(format!(
                "the iteration's factors would have {entries} entries or more; the limit is {max_entries} (use a larger cell size or a lower degree, or raise max_factor_entries)"
            ))
        };
        if block_entries > max_entries {
            return Err(too_large(block_entries));
        }

        Error::check()?;
        // The coarse level: its functions' part of the matrix, factored.
        let (coarse, columns) = condense::part(matrix, |mode| linear.get(mode) == Some(&true) && !is_own(own, mode));
        let factor = if coarse.is_empty() {
            None
        } else {
            Some(Factor::new(&columns, max_entries - block_entries).map_err(|e| match e {
                FactorError::TooLarge { entries, .. } => too_large(block_entries.saturating_add(entries)),
                // The equation it names is one of the coarse level's own.
                FactorError::NotPositiveDefinite { .. } | FactorError::Singular { .. } => {
                    Error::singular("the coarse level of the iteration's preconditioner")
                }
                // What is left has nothing of the size of the model in its wording.
                other => factor_error(other, 0),
            })?)
        };
        drop(columns);

        // The local level.
        Error::check()?;
        let found = parallel::map(blocks.len(), |block| Block::new(matrix, blocks.get(block).map(Vec::as_slice).unwrap_or_default()));
        let blocks = found.into_iter().collect::<Result<Vec<Block>>>()?;
        let levels = Levels {
            coarse_unknowns: coarse.len(),
            coarse_entries: factor.as_ref().map_or(0, Factor::entries),
            blocks: blocks.len(),
            block_entries,
            largest_block: blocks.iter().map(|block| block.unknowns.len()).max().unwrap_or(0),
        };
        let locals = vec![Vec::new(); blocks.len()];
        Ok(Schwarz { held: Vec::with_capacity(coarse.len()), coarse, factor, blocks, locals, levels })
    }

    /// `z` = M⁻¹ `r`.
    pub(crate) fn apply(&mut self, r: &[f64], z: &mut [f64]) -> Result<()> {
        z.fill(0.0);
        let blocks = &self.blocks;
        parallel::for_each_mut(&mut self.locals, |block, out| {
            if let Some(found) = blocks.get(block) {
                out.clear();
                out.extend(found.unknowns.iter().map(|unknown| r.get(*unknown).copied().unwrap_or(0.0)));
                packed::solve(&found.factor, out);
            }
        });
        for (block, local) in self.blocks.iter().zip(&self.locals) {
            for (unknown, value) in block.unknowns.iter().zip(local) {
                if let Some(slot) = z.get_mut(*unknown) {
                    *slot += value;
                }
            }
        }
        if let Some(factor) = &self.factor {
            self.held.clear();
            self.held.extend(self.coarse.iter().map(|unknown| r.get(*unknown).copied().unwrap_or(0.0)));
            factor.solve(&mut self.held)?;
            for (unknown, value) in self.coarse.iter().zip(&self.held) {
                if let Some(slot) = z.get_mut(*unknown) {
                    *slot += value;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::condense::tests::{loads, solved, springs};
    use crate::iterative;

    /// A grid of `nx` by `ny` elements in a plane: a function at every vertex, one on every
    /// edge and one inside every element. The number of functions, the functions of every
    /// element, which of them are those of the vertices, and the vertices in the grid's
    /// interior with the elements around each.
    struct Plane {
        modes: usize,
        lists: Vec<Vec<usize>>,
        linear: Vec<bool>,
        inner: Vec<Vec<u32>>,
    }

    fn plane(nx: usize, ny: usize) -> Plane {
        let vertices = (nx + 1) * (ny + 1);
        let along = nx * (ny + 1);
        let across = (nx + 1) * ny;
        let vertex = |i: usize, j: usize| i + (nx + 1) * j;
        let edge_along = |i: usize, j: usize| vertices + i + nx * j;
        let edge_across = |i: usize, j: usize| vertices + along + i + (nx + 1) * j;
        let inside = |i: usize, j: usize| vertices + along + across + i + nx * j;
        let mut lists = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                lists.push(vec![
                    vertex(i, j),
                    vertex(i + 1, j),
                    vertex(i, j + 1),
                    vertex(i + 1, j + 1),
                    edge_along(i, j),
                    edge_along(i, j + 1),
                    edge_across(i, j),
                    edge_across(i + 1, j),
                    inside(i, j),
                ]);
            }
        }
        let modes = vertices + along + across + nx * ny;
        let element = |i: usize, j: usize| (i + nx * j) as u32;
        let inner =
            (1..ny).flat_map(|j| (1..nx).map(move |i| vec![element(i - 1, j - 1), element(i, j - 1), element(i - 1, j), element(i, j)])).collect();
        Plane { modes, lists, linear: (0..modes).map(|mode| mode < vertices).collect(), inner }
    }

    fn slices(lists: &[Vec<usize>]) -> Vec<&[usize]> {
        lists.iter().map(Vec::as_slice).collect()
    }

    /// The functions that are not `own` and reach no element but those of `set`.
    fn within(lists: &[Vec<usize>], cells: usize, own: &[bool], set: &[u32]) -> Vec<usize> {
        (0..own.len())
            .filter(|mode| !own[*mode])
            .filter(|mode| {
                let reach: Vec<u32> = (0..cells).filter(|cell| lists[*cell].contains(mode)).map(|cell| cell as u32).collect();
                !reach.is_empty() && reach.iter().all(|cell| set.contains(cell))
            })
            .collect()
    }

    fn sorted(mut blocks: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
        blocks.sort();
        blocks
    }

    /// On a grid the blocks are those of the vertices in its interior: every function that
    /// reaches nothing but the elements around one. A vertex on the rim has fewer elements
    /// around it, all of them around a vertex inside, and no block of its own.
    #[test]
    fn the_blocks_are_the_elements_around_the_vertices() {
        for (nx, ny) in [(3, 3), (4, 2), (2, 2)] {
            let grid = plane(nx, ny);
            let lists = slices(&grid.lists);
            let own = condense::own(grid.modes, &lists, &[]);
            // The insides, the four corners and the edges of the rim.
            assert_eq!(own.iter().filter(|own| **own).count(), nx * ny + 4 + 2 * (nx + ny));
            let blocks = patches(grid.modes, &lists, &[], &own);
            let wanted: Vec<Vec<usize>> = grid.inner.iter().map(|set| within(&grid.lists, lists.len(), &own, set)).collect();
            assert_eq!(wanted.len(), (nx - 1) * (ny - 1));
            assert_eq!(sorted(blocks.clone()), sorted(wanted), "{nx} by {ny}");
            // Every function that is left in the system is in a block.
            for mode in (0..grid.modes).filter(|mode| !own[*mode]) {
                assert!(blocks.iter().any(|block| block.contains(&mode)), "{nx} by {ny}: function {mode}");
            }
            assert!(blocks.iter().all(|block| block.windows(2).all(|pair| pair[0] < pair[1])));
        }
        // Two elements: what they share reaches both, and the one block has all there is. One
        // element: its functions are its own, and nothing is left; were they not, the element
        // would be the block.
        let pair = plane(2, 1);
        let lists = slices(&pair.lists);
        let own = condense::own(pair.modes, &lists, &[]);
        assert_eq!(patches(pair.modes, &lists, &[], &own), [within(&pair.lists, 2, &own, &[0, 1])]);
        let one = plane(1, 1);
        let lists = slices(&one.lists);
        assert!(patches(one.modes, &lists, &[], &condense::own(one.modes, &lists, &[])).is_empty());
        assert_eq!(patches(one.modes, &lists, &[], &vec![false; one.modes]), [(0..one.modes).collect::<Vec<_>>()]);
        // No elements, and lists that name functions that are not there.
        assert!(patches(0, &[], &[], &[]).is_empty());
        assert!(patches(2, &[&[0, 7], &[7, 1]], &[&[1, 9]], &[false; 2]).iter().flatten().all(|mode| *mode < 2));
    }

    /// A function that reaches more elements than a vertex has around it is in no block of a
    /// vertex: every element it reaches is a block. Two elements that a joint couples are one
    /// more.
    #[test]
    fn what_reaches_far_and_what_a_joint_couples_have_blocks_too() {
        let mut grid = plane(3, 3);
        let far = grid.modes;
        grid.modes += 1;
        for list in &mut grid.lists {
            list.push(far);
        }
        // The elements at two corners, coupled.
        let coupled: Vec<usize> = grid.lists[0].iter().chain(&grid.lists[8]).copied().collect();
        grid.lists.push(coupled.clone());
        let lists = slices(&grid.lists);
        let own = condense::own(grid.modes, &lists[..9], &lists[9..]);
        // What a joint couples is no element's own.
        assert!(coupled.iter().all(|mode| !own[*mode]));
        let blocks = patches(grid.modes, &lists[..9], &lists[9..], &own);
        let mut wanted: Vec<Vec<usize>> = grid.inner.iter().map(|set| within(&grid.lists, 9, &own, set)).collect();
        assert!(wanted.iter().flatten().all(|mode| *mode != far));
        let kept = |list: &Vec<usize>| {
            let mut kept: Vec<usize> = list.iter().copied().filter(|mode| !own[*mode]).collect();
            kept.sort_unstable();
            kept.dedup();
            kept
        };
        wanted.extend(grid.lists.iter().map(kept));
        assert_eq!(blocks.len(), 4 + 9 + 1);
        assert_eq!(sorted(blocks.clone()), sorted(wanted));
        // The blocks of the vertices first, then the elements in their order, then the joint.
        assert_eq!(blocks[13], kept(&coupled));
        assert!(blocks[4..13].iter().all(|block| block.contains(&far)));
    }

    /// The matrix of springs on a grid, three of its vertices held, with the functions an
    /// element has to itself, and the blocks.
    fn sprung(nx: usize, ny: usize) -> (Plane, Csr, Vec<Vec<f64>>, Vec<bool>, Vec<Vec<usize>>) {
        let grid = plane(nx, ny);
        let (matrix, dense) = springs(grid.modes, &grid.lists, &[1, 2, nx + 2]);
        let lists = slices(&grid.lists);
        let own = condense::own(grid.modes, &lists, &[]);
        let blocks = patches(grid.modes, &lists, &[], &own);
        (grid, matrix, dense, own, blocks)
    }

    /// `r` through the inverse of the part of `dense` on the functions `part`, added to `z`.
    fn add_inverse(dense: &[Vec<f64>], part: &[usize], r: &[f64], z: &mut [f64]) {
        let unknowns: Vec<usize> = part.iter().flat_map(|mode| 3 * mode..3 * mode + 3).collect();
        let n = unknowns.len();
        let mut l: Vec<f64> = (0..n).flat_map(|i| (0..=i).map(move |j| (i, j))).map(|(i, j)| dense[unknowns[i]][unknowns[j]]).collect();
        assert!(packed::cholesky(&mut l, n, 0.0));
        let mut x: Vec<f64> = unknowns.iter().map(|unknown| r[*unknown]).collect();
        packed::solve(&l, &mut x);
        for (unknown, value) in unknowns.iter().zip(x) {
            z[*unknown] += value;
        }
    }

    /// What is applied is the sum the module's head gives, block by block and the coarse
    /// level: symmetric, positive, and nothing in the unknowns left out.
    #[test]
    fn the_preconditioner_is_the_sum_of_the_inverses_of_its_parts() {
        let (grid, matrix, dense, own, blocks) = sprung(4, 3);
        let mut schwarz = Schwarz::new(&matrix, &own, &grid.linear, &blocks, usize::MAX).unwrap();
        let coarse: Vec<usize> = (0..grid.modes).filter(|mode| grid.linear[*mode] && !own[*mode]).collect();
        let levels = schwarz.levels;
        assert_eq!((levels.blocks, levels.coarse_unknowns), (blocks.len(), 3 * coarse.len()));
        assert_eq!(levels.block_entries, blocks.iter().map(|block| packed::entries(3 * block.len())).sum::<usize>());
        assert_eq!(levels.largest_block, blocks.iter().map(|block| 3 * block.len()).max().unwrap());
        assert!(levels.coarse_entries >= 3 * coarse.len() && levels.entries() == levels.coarse_entries + levels.block_entries);
        assert_eq!(levels.multiplications(), 2.0 * levels.entries() as f64);

        let n = matrix.n;
        let vectors: Vec<Vec<f64>> = (0..3).map(|k| (0..n).map(|i| libm::sin(0.3 + (k + 1) as f64 * 0.7 * i as f64)).collect()).collect();
        let mut applied = Vec::new();
        for r in &vectors {
            let mut wanted = vec![0.0; n];
            for block in &blocks {
                add_inverse(&dense, block, r, &mut wanted);
            }
            add_inverse(&dense, &coarse, r, &mut wanted);
            let mut z = vec![f64::NAN; n];
            schwarz.apply(r, &mut z).unwrap();
            let largest = wanted.iter().fold(0.0f64, |most, x| most.max(x.abs()));
            for (unknown, (found, wanted)) in z.iter().zip(&wanted).enumerate() {
                assert!((found - wanted).abs() < 1e-12 * largest, "unknown {unknown}: {found} against {wanted}");
                assert!(!own[unknown / 3] || *found == 0.0);
            }
            applied.push(z);
        }
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
        for (a, za) in vectors.iter().zip(&applied) {
            assert!(dot(a, za) > 0.0);
            for (b, zb) in vectors.iter().zip(&applied) {
                assert!((dot(a, zb) - dot(b, za)).abs() < 1e-12 * dot(a, za).max(dot(b, zb)));
            }
        }
    }

    /// The condition number of M⁻¹ K on the unknowns that are not own, exact: the eigenvalues
    /// of M^½ K M^½ with M⁻¹ the applied preconditioner, both by dense eigensolution.
    fn condition(condensed: &Csr, own: &[bool], schwarz: &mut Schwarz) -> f64 {
        use fieldcraft_solver::eigen::symmetric_eigen;
        let n = condensed.n;
        let kept: Vec<usize> = (0..n).filter(|unknown| !own[unknown / 3]).collect();
        let m = kept.len();
        let mut k = vec![0.0; m * m];
        let mut p = vec![0.0; m * m];
        for (j, column) in kept.iter().enumerate() {
            let mut e = vec![0.0; n];
            e[*column] = 1.0;
            let mut z = vec![0.0; n];
            schwarz.apply(&e, &mut z).unwrap();
            for (i, unknown) in kept.iter().enumerate() {
                p[i * m + j] = z[*unknown];
            }
            let (columns, values) = condensed.row(*column);
            for (c, v) in columns.iter().zip(values) {
                if let Ok(i) = kept.binary_search(c) {
                    k[j * m + i] = *v;
                }
            }
        }
        // Symmetric to rounding: use the mean of each pair.
        for i in 0..m {
            for j in 0..i {
                let (a, b) = (0.5 * (p[i * m + j] + p[j * m + i]), 0.5 * (k[i * m + j] + k[j * m + i]));
                (p[i * m + j], p[j * m + i], k[i * m + j], k[j * m + i]) = (a, a, b, b);
            }
        }
        let (values, vectors) = symmetric_eigen(&p, m).unwrap();
        // M^½ = Q Λ^½ Qᵀ, and the product M^½ K M^½.
        let root: Vec<f64> = (0..m * m)
            .map(|index| (0..m).map(|l| vectors[(index / m) * m + l] * values[l].max(0.0).sqrt() * vectors[(index % m) * m + l]).sum())
            .collect();
        let mut half = vec![0.0; m * m];
        for i in 0..m {
            for l in 0..m {
                let a = root[i * m + l];
                for j in 0..m {
                    half[i * m + j] += a * k[l * m + j];
                }
            }
        }
        let mut whole = vec![0.0; m * m];
        for i in 0..m {
            for l in 0..m {
                let a = half[i * m + l];
                for j in 0..m {
                    whole[i * m + j] += a * root[l * m + j];
                }
            }
        }
        for i in 0..m {
            for j in 0..i {
                let a = 0.5 * (whole[i * m + j] + whole[j * m + i]);
                (whole[i * m + j], whole[j * m + i]) = (a, a);
            }
        }
        let (values, _) = symmetric_eigen(&whole, m).unwrap();
        values[m - 1] / values[0]
    }

    /// The system with the own unknowns taken out, iterated on with the preconditioner, has
    /// the solution of the whole system by a factorization, to the tolerance and in no more
    /// steps than [`crate::step_bound`] gives for the exact condition number; on one thread and on
    /// several, the same to the bit.
    #[test]
    fn the_iteration_with_it_solves_the_system() {
        let (grid, matrix, _, own, blocks) = sprung(9, 7);
        let lists = slices(&grid.lists);
        let load = loads(matrix.n);
        let whole = solved(&matrix, &load);
        let energy: f64 = whole.iter().zip(&load).map(|(x, f)| x * f).sum();
        let tolerance = 1e-8;
        let iterate = || {
            let (mut condensed, mut right) = (matrix.clone(), load.clone());
            condense::condense(&mut condensed, &mut right, &lists, &own, 8).unwrap();
            let mut schwarz = Schwarz::new(&condensed, &own, &grid.linear, &blocks, usize::MAX).unwrap();
            let kept: Vec<f64> = right.iter().enumerate().map(|(unknown, value)| if own[unknown / 3] { 0.0 } else { *value }).collect();
            let (mut u, run) = iterative::solve(
                &kept,
                &mut |p: &[f64], q: &mut [f64]| condense::times(&condensed, &own, p, q),
                &mut |r: &[f64], z: &mut [f64]| schwarz.apply(r, z),
                tolerance,
                matrix.n,
                &|| false,
            )
            .unwrap();
            condense::recover(&condensed, &right, &lists, &own, 8, &mut u).unwrap();
            (u, run)
        };
        let (u, run) = iterate();
        assert!(run.settled && run.error <= tolerance, "{run:?}");
        let kappa = {
            let (mut condensed, mut right) = (matrix.clone(), load.clone());
            condense::condense(&mut condensed, &mut right, &lists, &own, 8).unwrap();
            let mut schwarz = Schwarz::new(&condensed, &own, &grid.linear, &blocks, usize::MAX).unwrap();
            condition(&condensed, &own, &mut schwarz)
        };
        let bound = crate::step_bound(kappa, tolerance);
        assert!(run.steps <= bound && run.condition <= kappa * (1.0 + 1e-9), "{run:?}: kappa {kappa}, bound {bound}");
        // The error in the energy norm of the whole system.
        let error: Vec<f64> = u.iter().zip(&whole).map(|(a, b)| a - b).collect();
        let mut product = vec![0.0; matrix.n];
        matrix.mul(&error, &mut product);
        let off: f64 = error.iter().zip(&product).map(|(e, k)| e * k).sum();
        assert!(off <= tolerance * energy, "{off} of {energy}");
        for threads in [1, 3] {
            let (again, same) = fieldcraft_parallel::with_threads(threads, iterate);
            assert!(same == run && again.iter().zip(&u).all(|(a, b)| a.to_bits() == b.to_bits()), "{threads} threads");
        }
    }

    #[test]
    fn factors_that_do_not_fit_and_parts_that_are_singular_are_refused() {
        let (grid, matrix, _, own, blocks) = sprung(4, 3);
        let levels = Schwarz::new(&matrix, &own, &grid.linear, &blocks, usize::MAX).unwrap().levels;
        // Room for both levels and no more; for the blocks alone; for less.
        assert!(Schwarz::new(&matrix, &own, &grid.linear, &blocks, levels.entries()).is_ok());
        for room in [levels.entries() - 1, levels.block_entries, levels.block_entries - 1, 0] {
            let refused = Schwarz::new(&matrix, &own, &grid.linear, &blocks, room).err();
            assert!(matches!(&refused, Some(Error::Limit(message)) if message.contains(&room.to_string())), "{room}: {refused:?}");
        }
        // Without a coarse level there is none to factor.
        let none = vec![false; grid.modes];
        let levels = Schwarz::new(&matrix, &own, &none, &blocks, usize::MAX).unwrap().levels;
        assert_eq!((levels.coarse_unknowns, levels.coarse_entries), (0, 0));
        // Springs that nothing holds, every function of the coarse level: its matrix is that
        // of the whole system, which moves freely.
        let (free, _) = springs(grid.modes, &grid.lists, &[]);
        let all = vec![true; grid.modes];
        let nothing_own = vec![false; grid.modes];
        assert!(matches!(Schwarz::new(&free, &nothing_own, &all, &blocks, usize::MAX), Err(Error::Singular(_))));
        // A function with no stiffness in a block.
        let mut loose = matrix.clone();
        let lost = blocks[0][0];
        for r in 0..loose.n {
            for at in loose.ptr[r]..loose.ptr[r + 1] {
                if r / 3 == lost || loose.idx[at] / 3 == lost {
                    loose.val[at] = 0.0;
                }
            }
        }
        assert!(matches!(Schwarz::new(&loose, &own, &none, &blocks, usize::MAX), Err(Error::Singular(_))));
    }
}
