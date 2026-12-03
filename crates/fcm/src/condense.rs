//! The unknowns an element has to itself, taken out of a system before it is iterated on.
//!
//! A function that reaches one element alone (the functions of the interior of a cell, and
//! those of the faces, edges and vertices no other element shares) couples with the functions
//! of that element and with no others. With such unknowns o and the others s the system is
//!
//! K_ss u_s + K_so u_o = f_s,  K_os u_s + K_oo u_o = f_o,
//!
//! and K_oo falls into one block for every element. Taking them out leaves
//!
//! (K_ss − K_so K_oo⁻¹ K_os) u_s = f_s − K_so K_oo⁻¹ f_o,  u_o = K_oo⁻¹ (f_o − K_os u_s),
//!
//! the static condensation of the element's own unknowns (R. J. Guyan, *Reduction of stiffness
//! and mass matrices*, AIAA J. 3(2):380, 1965; E. L. Wilson, *The static condensation
//! algorithm*, Int. J. Numer. Meth. Engng 8(1):198–203, 1974). It is exact: the two lines
//! are the system. What is subtracted from K_ss lies between functions of one element, which
//! the matrix has entries for already, so the system is changed in place ([`condense`]): the
//! rows of the own unknowns are left as they were, and u_o is read from them once u_s is known
//! ([`recover`]). The system of the others is then the matrix without the rows and columns of
//! the own unknowns ([`times`], [`part`]).
//!
//! K_oo is factored with the tolerance of the sparse factorization ([`PIVOT_TOLERANCE`]),
//! each of an element's own unknowns against those of them before it. That is not the sparse
//! factorization's test, which takes an unknown against all it eliminated before it in its
//! own order: either may refuse what the other accepts.

use fieldcraft_parallel as parallel;
use fieldcraft_solver::cholesky::{PIVOT_TOLERANCE, UpperColumns};
use fieldcraft_solver::sparse::Csr;

use crate::dense::dot;
use crate::packed;
use crate::{Error, Result};

/// Whether the function `mode` is an element's own, by what [`own()`] found.
pub(crate) fn is_own(own: &[bool], mode: usize) -> bool {
    own.get(mode) == Some(&true)
}

/// Which of `modes` functions (three unknowns each) an element has to itself: those in the
/// list of one of the `elements` alone, once, and in none of `coupled`, the lists of the
/// functions of every two elements a joint couples.
pub(crate) fn own(modes: usize, elements: &[&[usize]], coupled: &[&[usize]]) -> Vec<bool> {
    let mut count = vec![0u8; modes];
    for mode in elements.iter().copied().flatten() {
        if let Some(count) = count.get_mut(*mode) {
            *count = count.saturating_add(1);
        }
    }
    for mode in coupled.iter().copied().flatten() {
        if let Some(count) = count.get_mut(*mode) {
            *count = u8::MAX;
        }
    }
    count.into_iter().map(|count| count == 1).collect()
}

/// What an element's own unknowns have in the system.
struct Cell {
    /// The element's own unknowns, rising.
    own: Vec<usize>,
    /// Its other unknowns, rising.
    rest: Vec<usize>,
    /// The Cholesky factor of K_oo ([`packed`]).
    factor: Vec<f64>,
    /// K_os by columns: the column of each of `rest`, `own.len()` entries.
    across: Vec<f64>,
}

fn broken(what: &str) -> Error {
    Error::Internal(format!("the unknowns an element has to itself: {what}"))
}

impl Cell {
    /// Read from the rows of `matrix` for the element of the functions `list`; `None` for an
    /// element with no unknowns of its own.
    fn new(matrix: &Csr, list: &[usize], own: &[bool]) -> Result<Option<Cell>> {
        let unknowns = |keep: bool| {
            let mut modes: Vec<usize> = list.iter().copied().filter(|mode| is_own(own, *mode) == keep).collect();
            modes.sort_unstable();
            modes.dedup();
            modes.into_iter().flat_map(|mode| 3 * mode..3 * mode + 3).collect::<Vec<usize>>()
        };
        let (mine, rest) = (unknowns(true), unknowns(false));
        if mine.is_empty() {
            return Ok(None);
        }
        let n = mine.len();
        let mut factor = vec![0.0; packed::entries(n)];
        let mut across = vec![0.0; n * rest.len()];
        for (i, unknown) in mine.iter().enumerate() {
            let (columns, values) = matrix.row(*unknown);
            for (column, value) in columns.iter().zip(values) {
                if is_own(own, column / 3) {
                    let j = mine.binary_search(column).map_err(|_| broken("one couples with another element's"))?;
                    if let Some(slot) = factor.get_mut(i * (i + 1) / 2 + j).filter(|_| j <= i) {
                        *slot = *value;
                    }
                } else {
                    let j = rest.binary_search(column).map_err(|_| broken("one couples outside its element"))?;
                    if let Some(slot) = across.get_mut(j * n + i) {
                        *slot = *value;
                    }
                }
            }
        }
        if !packed::cholesky(&mut factor, n, PIVOT_TOLERANCE) {
            return Err(Error::singular("the unknowns a cell has to itself"));
        }
        Ok(Some(Cell { own: mine, rest, factor, across }))
    }

    /// The column of K_os of the `j`-th of the other unknowns.
    fn column(&self, j: usize) -> &[f64] {
        let n = self.own.len();
        self.across.get(j * n..(j + 1) * n).unwrap_or_default()
    }
}

/// Add the matrices of a batch of elements to `matrix`: `updates` has the unknowns of each,
/// rising, and its square matrix on them. Every row is changed on its own, by the elements in
/// their order, and the rows on all threads, so every entry is summed in the order of the
/// elements whatever the threads. An entry `matrix` has no place for is an error.
fn add_all(matrix: &mut Csr, updates: &[(&[usize], &[f64])]) -> Result<()> {
    /// A row of the matrix and the elements that change it: (the row, the element, the row
    /// of the element's matrix).
    struct Row<'a> {
        columns: &'a [usize],
        values: &'a mut [f64],
        changes: &'a [(usize, usize, usize)],
        failed: bool,
    }
    let mut changes: Vec<(usize, usize, usize)> = updates
        .iter()
        .enumerate()
        .flat_map(|(which, (unknowns, _))| unknowns.iter().enumerate().map(move |(local, row)| (*row, which, local)))
        .collect();
    changes.sort_unstable();
    let Csr { ptr, idx, val, .. } = matrix;
    let mut rows = Vec::new();
    // The values after the rows already taken, and where they start.
    let (mut rest, mut at) = (val.as_mut_slice(), 0usize);
    for changes in changes.chunk_by(|a, b| a.0 == b.0) {
        let Some(&(row, ..)) = changes.first() else { continue };
        let (Some(&from), Some(&to)) = (ptr.get(row), ptr.get(row + 1)) else { return Err(broken("a row the matrix does not have")) };
        let taken = from.checked_sub(at).and_then(|skip| std::mem::take(&mut rest).split_at_mut_checked(skip));
        let Some((values, tail)) = taken.and_then(|(_, tail)| tail.split_at_mut_checked(to.checked_sub(from)?)) else {
            return Err(broken("rows of the matrix that are out of order"));
        };
        (rest, at) = (tail, to);
        rows.push(Row { columns: idx.get(from..to).ok_or_else(|| broken("a row without its columns"))?, values, changes, failed: false });
    }
    parallel::for_each_mut(&mut rows, |_, row| {
        for (_, which, local) in row.changes {
            let entries = updates
                .get(*which)
                .and_then(|(unknowns, update)| Some((unknowns, update.get(local * unknowns.len()..(local + 1) * unknowns.len())?)));
            let Some((unknowns, entries)) = entries else {
                row.failed = true;
                continue;
            };
            // Both lists rise: one pass over the row.
            let mut at = 0;
            for (column, entry) in unknowns.iter().zip(entries) {
                while row.columns.get(at).is_some_and(|found| found < column) {
                    at += 1;
                }
                match row.values.get_mut(at).filter(|_| row.columns.get(at) == Some(column)) {
                    Some(slot) => *slot += entry,
                    None => row.failed = true,
                }
            }
        }
    });
    if rows.iter().any(|row| row.failed) {
        return Err(broken("an entry between two of an element's unknowns that the matrix has no place for"));
    }
    Ok(())
}

/// Take the unknowns that are `own` to an element out of the system of `matrix` and `load`,
/// in place: the entries between the other unknowns and their loads become those of the
/// module's second line, and the rows and the loads of the own unknowns stay as they were, for
/// [`recover`]. `elements` has the functions of every element ([`own()`]); `batch` elements
/// are worked out at a time, on all threads, and taken off the matrix in their order
/// ([`add_all`]).
///
/// Fails with [`Error::Singular`] where the own unknowns of an element are not determined.
pub(crate) fn condense(matrix: &mut Csr, load: &mut [f64], elements: &[&[usize]], own: &[bool], batch: usize) -> Result<()> {
    for block in parallel::blocks(elements.len(), batch) {
        Error::check()?;
        let first = block.start;
        let found = {
            let (matrix, load) = (&*matrix, &*load);
            parallel::map(block.len(), |i| -> Result<Option<(Cell, Vec<f64>, Vec<f64>)>> {
                let Some(list) = elements.get(first + i) else { return Ok(None) };
                let Some(cell) = Cell::new(matrix, list, own)? else { return Ok(None) };
                let (n, m) = (cell.own.len(), cell.rest.len());
                // X = K_oo⁻¹ K_os by columns, and y = K_oo⁻¹ f_o.
                let mut solved = cell.across.clone();
                for column in solved.chunks_mut(n) {
                    packed::solve(&cell.factor, column);
                }
                let mut y: Vec<f64> = cell.own.iter().map(|unknown| load.get(*unknown).copied().unwrap_or(0.0)).collect();
                packed::solve(&cell.factor, &mut y);
                // K_so X, the upper triangle and its mirror, so that the matrix stays symmetric
                // to the bit; and K_so y. Both with the sign they are added with.
                let mut update = vec![0.0; m * m];
                let mut down = vec![0.0; m];
                for a in 0..m {
                    let column = cell.column(a);
                    for b in a..m {
                        let value = -dot(column, solved.get(b * n..(b + 1) * n).unwrap_or_default());
                        if let Some(slot) = update.get_mut(a * m + b) {
                            *slot = value;
                        }
                        if let Some(slot) = update.get_mut(b * m + a) {
                            *slot = value;
                        }
                    }
                    if let Some(slot) = down.get_mut(a) {
                        *slot = -dot(column, &y);
                    }
                }
                Ok(Some((cell, update, down)))
            })
        };
        let found: Vec<(Cell, Vec<f64>, Vec<f64>)> = found.into_iter().filter_map(Result::transpose).collect::<Result<_>>()?;
        let updates: Vec<(&[usize], &[f64])> = found.iter().map(|(cell, update, _)| (cell.rest.as_slice(), update.as_slice())).collect();
        add_all(matrix, &updates)?;
        for (cell, _, down) in &found {
            for (unknown, value) in cell.rest.iter().zip(down) {
                if let Some(slot) = load.get_mut(*unknown) {
                    *slot += value;
                }
            }
        }
    }
    Ok(())
}

/// The own unknowns of every element from the others in `u`, written into `u`: the module's
/// third line, read from the rows and the loads [`condense`] left as they were. The arguments
/// are those of [`condense`], after it.
pub(crate) fn recover(matrix: &Csr, load: &[f64], elements: &[&[usize]], own: &[bool], batch: usize, u: &mut [f64]) -> Result<()> {
    for block in parallel::blocks(elements.len(), batch) {
        Error::check()?;
        let first = block.start;
        let found = {
            let u = &*u;
            parallel::map(block.len(), |i| -> Result<Option<(Vec<usize>, Vec<f64>)>> {
                let Some(list) = elements.get(first + i) else { return Ok(None) };
                let Some(cell) = Cell::new(matrix, list, own)? else { return Ok(None) };
                let mut right: Vec<f64> = cell.own.iter().map(|unknown| load.get(*unknown).copied().unwrap_or(0.0)).collect();
                for (j, unknown) in cell.rest.iter().enumerate() {
                    let value = u.get(*unknown).copied().unwrap_or(0.0);
                    for (slot, entry) in right.iter_mut().zip(cell.column(j)) {
                        *slot -= entry * value;
                    }
                }
                packed::solve(&cell.factor, &mut right);
                Ok(Some((cell.own, right)))
            })
        };
        for found in found {
            let Some((unknowns, values)) = found? else { continue };
            for (unknown, value) in unknowns.iter().zip(values) {
                if let Some(slot) = u.get_mut(*unknown) {
                    *slot = value;
                }
            }
        }
    }
    Ok(())
}

/// Rows a task of [`times`] takes.
const ROWS: usize = 512;

/// `q` = K `p` for the system without the own unknowns: the rows of the others, and nothing in
/// the rows of the own. `p` has nothing in the own unknowns (what it has there is multiplied
/// with the entries [`condense`] left in their columns). Every row is summed in the order of
/// its columns, the rows on all threads.
pub(crate) fn times(matrix: &Csr, own: &[bool], p: &[f64], q: &mut [f64]) {
    let n = matrix.n.min(q.len());
    parallel::chunks_mut(q.get_mut(..n).unwrap_or_default(), ROWS, |block, rows| {
        for (i, out) in rows.iter_mut().enumerate() {
            let row = block * ROWS + i;
            *out = if is_own(own, row / 3) {
                0.0
            } else {
                let (columns, values) = matrix.row(row);
                columns.iter().zip(values).map(|(column, value)| value * p.get(*column).copied().unwrap_or(0.0)).sum()
            };
        }
    });
}

/// The entries a product of [`times`] reads: those of the rows of the unknowns that are not
/// own, the ones in the columns of the own unknowns with them.
pub(crate) fn entries(matrix: &Csr, own: &[bool]) -> usize {
    let rows = matrix.ptr.windows(2).enumerate().filter(|(row, _)| !is_own(own, row / 3));
    rows.fold(0usize, |sum, (_, ends)| sum.saturating_add(ends[1].saturating_sub(ends[0])))
}

/// The part of `matrix` on the functions `keep` names (three unknowns each), as the sparse
/// factorization reads a matrix: its unknowns, rising, and the upper triangle by columns on
/// them, numbered as they come.
pub(crate) fn part(matrix: &Csr, keep: impl Fn(usize) -> bool) -> (Vec<usize>, UpperColumns) {
    let unknowns: Vec<usize> = (0..matrix.n).filter(|unknown| keep(unknown / 3)).collect();
    let mut place = vec![usize::MAX; matrix.n];
    for (at, unknown) in unknowns.iter().enumerate() {
        if let Some(slot) = place.get_mut(*unknown) {
            *slot = at;
        }
    }
    // A row up to its diagonal is the column of the upper triangle.
    let place = &place;
    let within = |unknown: usize| {
        let (columns, values) = matrix.row(unknown);
        let placed = move |column: &usize| place.get(*column).copied().filter(|at| *at != usize::MAX);
        columns
            .iter()
            .zip(values)
            .take_while(move |(column, _)| **column <= unknown)
            .filter_map(move |(column, value)| Some((placed(column)?, *value)))
    };
    let counts = parallel::map_grained(unknowns.len(), ROWS, |k| unknowns.get(k).map_or(0, |unknown| within(*unknown).count()));
    let mut ptr = Vec::with_capacity(unknowns.len() + 1);
    ptr.push(0usize);
    for count in counts {
        ptr.push(ptr.last().copied().unwrap_or(0) + count);
    }
    let total = ptr.last().copied().unwrap_or(0);
    let (mut idx, mut val) = (Vec::with_capacity(total), Vec::with_capacity(total));
    for unknown in &unknowns {
        for (at, value) in within(*unknown) {
            idx.push(at);
            val.push(value);
        }
    }
    let n = unknowns.len();
    (unknowns, UpperColumns { n, ptr, idx, val })
}

#[cfg(test)]
pub(crate) mod tests {
    use fieldcraft_solver::cholesky::Factor;

    use super::*;

    /// The stiffness of springs between every two functions of each of `lists`, in every
    /// component and a little between the components, with the functions `held` held by
    /// springs of their own: by rows, with all nine entries for every two functions of a list,
    /// and the same as a dense matrix.
    pub(crate) fn springs(modes: usize, lists: &[Vec<usize>], held: &[usize]) -> (Csr, Vec<Vec<f64>>) {
        let n = 3 * modes;
        let mut dense = vec![vec![0.0f64; n]; n];
        for list in lists {
            for (a, first) in list.iter().enumerate() {
                for second in &list[a + 1..] {
                    for c in 0..3 {
                        let (i, j) = (3 * first + c, 3 * second + c);
                        let stiffness = 1.0 + 0.1 * c as f64 + 0.01 * (first + second) as f64;
                        dense[i][i] += stiffness;
                        dense[j][j] += stiffness;
                        dense[i][j] -= stiffness;
                        dense[j][i] -= stiffness;
                        // The components pull on each other a little.
                        let (k, l) = (3 * first + (c + 1) % 3, 3 * second + c);
                        dense[k][k] += 0.1;
                        dense[l][l] += 0.1;
                        dense[k][l] -= 0.1;
                        dense[l][k] -= 0.1;
                    }
                }
            }
        }
        for mode in held {
            for c in 0..3 {
                dense[3 * mode + c][3 * mode + c] += 2.0;
            }
        }
        let mut together = vec![vec![false; modes]; modes];
        for list in lists {
            for a in list {
                for b in list {
                    together[*a][*b] = true;
                }
            }
        }
        let (mut ptr, mut idx, mut val) = (vec![0], Vec::new(), Vec::new());
        for (i, row) in dense.iter().enumerate() {
            for (j, value) in row.iter().enumerate() {
                if together[i / 3][j / 3] {
                    idx.push(j);
                    val.push(*value);
                }
            }
            ptr.push(idx.len());
        }
        (Csr { n, ptr, idx, val }, dense)
    }

    /// Loads of our own for `n` unknowns.
    pub(crate) fn loads(n: usize) -> Vec<f64> {
        (0..n).map(|i| 1.0 + (i % 5) as f64 - 0.3 * (i % 7) as f64).collect()
    }

    /// A chain of elements of three functions each: two shared with the neighbours (one with
    /// each) and one of its own in the middle. The first element has its first function to
    /// itself as well, and the last has four functions, three of them its own. The first
    /// function is held.
    fn chain(elements: usize) -> (Csr, Vec<f64>, Vec<Vec<usize>>) {
        let modes = 2 * elements + 2;
        let lists: Vec<Vec<usize>> = (0..elements)
            .map(|e| if e + 1 < elements { vec![2 * e, 2 * e + 1, 2 * e + 2] } else { vec![2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3] })
            .collect();
        let (matrix, _) = springs(modes, &lists, &[0]);
        let load = loads(matrix.n);
        (matrix, load, lists)
    }

    pub(crate) fn solved(matrix: &Csr, load: &[f64]) -> Vec<f64> {
        let mut u = load.to_vec();
        Factor::new(&UpperColumns::from_symmetric(matrix), usize::MAX).unwrap().solve(&mut u).unwrap();
        u
    }

    /// The system without the own unknowns, solved, and the own unknowns read back, is the
    /// solution of the whole system; the matrix stays symmetric to the bit, and the rows of
    /// the own unknowns are left alone. In batches of any size, the same to the bit.
    #[test]
    fn the_system_without_the_own_unknowns_has_the_solution_of_the_whole() {
        let elements = 7;
        let (matrix, load, lists) = chain(elements);
        let lists: Vec<&[usize]> = lists.iter().map(Vec::as_slice).collect();
        let modes = matrix.n / 3;
        let own = own(modes, &lists, &[]);
        // The middle function of every element, the first of the first and the last two of
        // the last.
        assert_eq!(own.iter().enumerate().filter(|(_, own)| **own).map(|(mode, _)| mode).collect::<Vec<_>>(), [0, 1, 3, 5, 7, 9, 11, 13, 14, 15]);
        let whole = solved(&matrix, &load);

        let mut results = Vec::new();
        for batch in [1, 3, 64] {
            let (mut condensed, mut right) = (matrix.clone(), load.clone());
            condense(&mut condensed, &mut right, &lists, &own, batch).unwrap();
            // What a product reads: the rows of the other unknowns, whole.
            let read: usize = (0..condensed.n).filter(|r| !own[r / 3]).map(|r| condensed.row(r).0.len()).sum();
            assert!(entries(&condensed, &own) == read && read < condensed.idx.len());
            for r in 0..condensed.n {
                let (columns, values) = condensed.row(r);
                if own[r / 3] {
                    assert_eq!(condensed.row(r), matrix.row(r));
                    assert_eq!(right[r], load[r]);
                }
                for (column, value) in columns.iter().zip(values) {
                    let (others, mirrored) = condensed.row(*column);
                    let at = others.binary_search(&r).unwrap();
                    assert_eq!(value.to_bits(), mirrored[at].to_bits(), "({r}, {column})");
                }
            }
            // The other unknowns alone: their part of the changed matrix.
            let (kept, columns) = part(&condensed, |mode| !own[mode]);
            assert_eq!(kept, (0..condensed.n).filter(|r| !own[r / 3]).collect::<Vec<_>>());
            let mut reduced: Vec<f64> = kept.iter().map(|r| right[*r]).collect();
            Factor::new(&columns, usize::MAX).unwrap().solve(&mut reduced).unwrap();
            let mut u = vec![0.0; condensed.n];
            for (r, value) in kept.iter().zip(&reduced) {
                u[*r] = *value;
            }
            // The product with it gives the loads of the others back, and nothing in the rows
            // of the own.
            let mut back = vec![f64::NAN; condensed.n];
            times(&condensed, &own, &u, &mut back);
            let largest = right.iter().fold(0.0f64, |most, x| most.max(x.abs()));
            for (r, (found, wanted)) in back.iter().zip(&right).enumerate() {
                if own[r / 3] {
                    assert_eq!(*found, 0.0);
                } else {
                    assert!((found - wanted).abs() < 1e-12 * largest, "load {r}: {found} against {wanted}");
                }
            }
            recover(&condensed, &right, &lists, &own, batch, &mut u).unwrap();
            let largest = whole.iter().fold(0.0f64, |most, x| most.max(x.abs()));
            for (r, (found, wanted)) in u.iter().zip(&whole).enumerate() {
                assert!((found - wanted).abs() < 1e-12 * largest, "unknown {r}: {found} against {wanted}");
            }
            results.push((condensed, right, u));
        }
        assert!(results.windows(2).all(|pair| pair[0] == pair[1]));
    }

    /// A function that a joint couples is no element's own, whatever it reaches; one that no
    /// list has, and a list that names what is not there, are passed over.
    #[test]
    fn a_function_a_joint_couples_is_not_an_elements_own() {
        let lists: [&[usize]; 3] = [&[0, 1, 2], &[2, 3, 9], &[1, 3]];
        assert_eq!(own(6, &lists[..2], &lists[2..]), [true, false, false, false, false, false]);
        assert_eq!(own(6, &lists[..2], &[]), [true, true, false, true, false, false]);
        // Coupled alone, a function is no element's; listed twice by its element, neither.
        assert_eq!(own(6, &lists[..1], &[&[5]]), [true, true, true, false, false, false]);
        assert_eq!(own(3, &[&[0, 1, 1]], &[]), [true, false, false]);
        assert!(own(0, &lists[..2], &lists[2..]).is_empty());
    }

    /// Own unknowns that nothing determines are refused as singular, and a matrix whose own
    /// unknowns couple outside their element as broken.
    #[test]
    fn own_unknowns_that_are_not_determined_are_refused() {
        let (mut matrix, mut load, lists) = chain(3);
        let lists: Vec<&[usize]> = lists.iter().map(Vec::as_slice).collect();
        let own = own(matrix.n / 3, &lists, &[]);
        // The rows and columns of the first own function are nothing.
        for r in 0..matrix.n {
            let (from, to) = (matrix.ptr[r], matrix.ptr[r + 1]);
            for at in from..to {
                if r / 3 == 1 || matrix.idx[at] / 3 == 1 {
                    matrix.val[at] = 0.0;
                }
            }
        }
        assert!(matches!(condense(&mut matrix, &mut load, &lists, &own, 8), Err(Error::Singular(_))));
        // A function called own that reaches two elements.
        let (mut matrix, mut load, _) = chain(3);
        let mut wrong = own.clone();
        wrong[2] = true;
        assert!(matches!(condense(&mut matrix, &mut load, &lists, &wrong, 8), Err(Error::Internal(_))));
    }
}
