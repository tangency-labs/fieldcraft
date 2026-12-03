//! Small dense symmetric matrices, row-major: the Cholesky factorization of a cell matrix and the
//! largest eigenvalue of a symmetric pencil, for the Nitsche parameter of a cell.
//!
//! The pencil is H x = λ V x with H the traction matrix of the cell's supported pieces and V its
//! stiffness. H has a low rank: the tractions on a flat face are polynomials on that face, far
//! fewer than the cell's modes. So H is factored first, H = FᵀF with as many rows as its rank,
//! and the eigenvalue is found on a matrix of that size.

/// Power iterations, at most. The Rayleigh quotient converges with the square of the ratio of
/// the two largest eigenvalues, so a 1 % gap is resolved before this. Eigenvalues closer than
/// that can leave the quotient still moving by more than [`CONVERGED`] when the iterations are
/// used up, and [`largest_eigenvalue`] says so. The quotient is close all the same: from a
/// random start its relative error after k steps is of the order of ln(r) / k on average
/// whatever the eigenvalues are (J. Kuczyński, H. Woźniakowski, *Estimating the largest
/// eigenvalue by the power and Lanczos algorithms with a random start*, SIAM J. Matrix Anal.
/// Appl. 13(4):1094–1122, 1992), about a hundredth here, where the Nitsche parameter leaves a
/// factor of two. That is an average over the starts and no promise for the one start used, so
/// the factor of two is checked for every value ([`largest_eigenvalue`]).
const MAX_ITERATIONS: usize = 1000;
/// The iteration stops when the Rayleigh quotient changes by less than this fraction.
const CONVERGED: f64 = 1e-9; // unit-factors: a relative change of the eigenvalue

/// What the value of [`largest_eigenvalue`] is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Estimate {
    /// The Rayleigh quotient the iteration settled on: it moved by no more than [`CONVERGED`]
    /// in its last step.
    Settled,
    /// The Rayleigh quotient of an iteration that used its steps up ([`MAX_ITERATIONS`]).
    Unsettled,
    /// An upper bound of the eigenvalue: the quotient was found to be less than half of it.
    Bound,
}

/// The vectors that the symmetric positive semi-definite `a` (n × n, row-major) gives no
/// energy: a basis of its null space, one vector for every unit of rank it lacks, each with a
/// one in a place of its own and nothing in the others' places.
///
/// By the Cholesky decomposition with complete pivoting ([`pivoted_factor`]): the largest of
/// the diagonal that is left is the next pivot, P A Pᵀ = RᵀR, and the decomposition stops when
/// that largest is no more than a tolerance. What is left then is taken for nothing, and every
/// column left is free: with R₁₁ the factor's columns at the pivots and R₁₂ the others, the
/// vector of a column left has a one there and −R₁₁⁻¹ R₁₂ of its column in the pivots' places.
/// The decomposition of such a matrix is analysed by N. J. Higham, *Analysis of the Cholesky
/// decomposition of a semi-definite matrix*, in Reliable Numerical Computation, Oxford
/// University Press 1990, pp. 161–186.
///
/// The tolerance is n (ε + `off`) times the largest diagonal entry of `a`. n ε of it is the
/// cutoff of [`low_rank_factor`], for a matrix that is what it should be; it is twice what
/// LAPACK's `DPSTRF` takes when it is given none (its documentation: "N*U*MAX( A(K,K) )", U
/// the rounding unit, half of ε). `off` is what the entries of `a` may be off by, as a
/// fraction of its largest diagonal entry (they are sums that were rounded): such a change of
/// a symmetric matrix of n rows moves no eigenvalue by more than n times it (its norm is no
/// more than n times its largest entry, and by Weyl's inequality no eigenvalue moves by more
/// than the norm). That is why the tolerance has this form. It is no bound of the pivots
/// that are left, which are not eigenvalues: what the decomposition leaves of a matrix that
/// lacks rank is its change times a factor that depends on the matrix (Higham's analysis).
///
/// `None` when `a` is not n × n, holds a number that is none, or `off` is no fraction.
pub(crate) fn null_space(a: &[f64], n: usize, off: f64) -> Option<Vec<Vec<f64>>> {
    if a.len() != n * n || a.iter().any(|x| !x.is_finite()) || !(off >= 0.0 && off.is_finite()) {
        return None;
    }
    let (factor, pivots) = pivoted_factor(a, n, n as f64 * (f64::EPSILON + off));
    let mut left = vec![true; n];
    for pivot in &pivots {
        left[*pivot] = false;
    }
    // No row of the factor where nothing was factored (and no chunks of no numbers).
    let rows: Vec<&[f64]> = factor.chunks_exact(n.max(1)).collect();
    let mut free = Vec::with_capacity(n - pivots.len());
    for column in (0..n).filter(|column| left[*column]) {
        // R₁₁ y = the column of R₁₂, from the last pivot back.
        let mut held: Vec<f64> = rows.iter().map(|row| row[column]).collect();
        for (k, row) in rows.iter().enumerate().rev() {
            let mut value = held[k];
            for later in k + 1..pivots.len() {
                value -= row[pivots[later]] * held[later];
            }
            held[k] = value / row[pivots[k]];
        }
        let mut vector = vec![0.0; n];
        for (pivot, value) in pivots.iter().zip(&held) {
            vector[*pivot] = -value;
        }
        vector[column] = 1.0;
        free.push(vector);
    }
    Some(free)
}

/// Factor the symmetric positive definite `a` (n × n) in place: its lower triangle becomes L
/// with A = L Lᵀ (the upper triangle is left as it was). False when a pivot is not positive.
pub(crate) fn cholesky(a: &mut [f64], n: usize) -> bool {
    if a.len() != n * n {
        return false;
    }
    for j in 0..n {
        let mut d = a[j * n + j];
        for k in 0..j {
            d -= a[j * n + k] * a[j * n + k];
        }
        if !(d > 0.0) || !d.is_finite() {
            return false;
        }
        let d = d.sqrt();
        a[j * n + j] = d;
        for i in j + 1..n {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= a[i * n + k] * a[j * n + k];
            }
            a[i * n + j] = s / d;
        }
    }
    true
}

/// Solve L y = b in place.
fn forward(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i * n + k] * b[k];
        }
        b[i] = s / l[i * n + i];
    }
}

pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// A factor F (r rows of n, row-major) of the symmetric positive semidefinite `h` (n × n) with
/// FᵀF = H, by the Cholesky factorization with diagonal pivoting: each step takes the largest
/// diagonal entry left as its pivot, and the factorization stops at the numerical rank r, when
/// no diagonal entry left exceeds n ε times the largest of H (N. J. Higham, *Accuracy and
/// Stability of Numerical Algorithms*, 2nd ed., SIAM 2002, §10.3). A step costs n times the
/// steps before it, so a matrix of low rank is factored in n r² operations.
///
/// The cutoff is in H's own scale on purpose. H is a sum of products of rounded numbers, so
/// what of it lies below n ε of its largest entry is rounding and holds no direction of the
/// tractions; scaling H by the stiffness before the cutoff would divide that rounding by the
/// smallest stiffnesses of the cell and could return it as the largest eigenvalue. What is left
/// out has a trace below n² ε max(H), so it can raise the eigenvalue Λ of the pencil
/// ([`largest_eigenvalue`]) by no more than that over the smallest eigenvalue of the stiffness:
/// a part n² ε cond(V) of Λ at most, where the Nitsche parameter 2Λ leaves a factor of two.
pub(crate) fn low_rank_factor(h: &[f64], n: usize) -> Vec<f64> {
    pivoted_factor(h, n, n as f64 * f64::EPSILON).0
}

/// The Cholesky factorization with diagonal pivoting of the symmetric positive semidefinite
/// `h` (n × n) as far as its numerical rank r: the factor F (r rows of n, row-major) with
/// FᵀF = H, and the pivots in their order. Each step takes the largest diagonal entry left as
/// its pivot, and the factorization stops when none left exceeds `fraction` times the largest
/// of H. A row of F is zero at the pivots before its own, so in the pivots' order F is upper
/// triangular. Nothing when `h` is not n × n or its largest diagonal entry is no positive
/// number.
fn pivoted_factor(h: &[f64], n: usize, fraction: f64) -> (Vec<f64>, Vec<usize>) {
    let mut factor: Vec<f64> = Vec::new();
    let mut pivots: Vec<usize> = Vec::new();
    if n == 0 || h.len() != n * n {
        return (factor, pivots);
    }
    let mut diagonal: Vec<f64> = (0..n).map(|i| h[i * n + i]).collect();
    let largest = diagonal.iter().copied().fold(0.0, f64::max);
    if !(largest > 0.0) || !largest.is_finite() {
        return (factor, pivots);
    }
    let small = fraction * largest;
    for _ in 0..n {
        // The first of the largest entries, so the order never depends on rounding ties.
        let (mut pivot, mut value) = (0, 0.0);
        for (i, d) in diagonal.iter().enumerate() {
            if *d > value {
                (pivot, value) = (i, *d);
            }
        }
        if !(value > small) {
            break;
        }
        // The pivot's row of what is left of H: its row of H less the rows found so far.
        let mut row = h[pivot * n..(pivot + 1) * n].to_vec();
        for earlier in factor.chunks_exact(n) {
            let scale = earlier[pivot];
            for (x, e) in row.iter_mut().zip(earlier) {
                *x -= scale * e;
            }
        }
        if !(row[pivot] > 0.0) || !row[pivot].is_finite() {
            break;
        }
        let root = row[pivot].sqrt();
        for x in &mut row {
            *x /= root;
        }
        // What is left is zero in the rows and columns of the pivots.
        for &done in &pivots {
            row[done] = 0.0;
        }
        for (d, x) in diagonal.iter_mut().zip(&row) {
            *d -= x * x;
        }
        diagonal[pivot] = 0.0;
        pivots.push(pivot);
        factor.extend_from_slice(&row);
    }
    (factor, pivots)
}

/// The largest eigenvalue λ of H x = λ (L Lᵀ) x for a symmetric positive semidefinite `h` and
/// the Cholesky factor `l` of a positive definite matrix (both n × n). With H = FᵀF
/// ([`low_rank_factor`]) it is the largest eigenvalue of Y Yᵀ, Y = F L⁻ᵀ, a matrix of the size of
/// H's rank ([`largest_of`]). `None` when a number on the way is not finite.
pub(crate) fn largest_eigenvalue(h: &[f64], l: &[f64], n: usize) -> Option<(f64, Estimate)> {
    if n == 0 || h.len() != n * n || l.len() != n * n {
        return Some((0.0, Estimate::Settled));
    }
    let mut rows = low_rank_factor(h, n);
    let r = rows.len() / n;
    if r == 0 {
        return Some((0.0, Estimate::Settled));
    }
    for row in rows.chunks_exact_mut(n) {
        forward(l, n, row);
    }
    let mut small = vec![0.0; r * r];
    for (i, a) in rows.chunks_exact(n).enumerate() {
        for (j, b) in rows.chunks_exact(n).enumerate().take(i + 1) {
            let value = dot(a, b);
            small[i * r + j] = value;
            small[j * r + i] = value;
        }
    }
    drop(rows);
    largest_of(small, r, start(r))
}

/// The start of the power iteration on a matrix of size `r`: a fixed pseudo-random vector (a
/// linear congruential sequence) of unit length, the same on every run.
fn start(r: usize) -> Vec<f64> {
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    let mut y: Vec<f64> = (0..r)
        .map(|_| {
            state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        })
        .collect();
    let norm = dot(&y, &y).sqrt();
    y.iter_mut().for_each(|x| *x /= norm);
    y
}

/// A power of two that takes a finite `x` other than zero to between 1 and 2 in magnitude, or
/// as close to it as a normal number can: scaling by it is exact. (Some power of two for zero
/// and for what is not finite, which no scaling helps.)
fn to_unit_binade(x: f64) -> f64 {
    // 2¹⁰²² is the largest power of two whose reciprocal is a normal number too.
    libm::scalbn(1.0, -libm::ilogb(x).clamp(-1022, 1022))
}

/// The largest eigenvalue of the symmetric positive semidefinite `s` (r × r, row-major), by
/// power iteration from the unit vector `y` (the solver's is [`start`]), and what the value is
/// ([`Estimate`]).
///
/// A Rayleigh quotient never exceeds the eigenvalue, and nothing keeps it from stopping far
/// below: the iterations can be used up first, and a start that holds next to nothing of the
/// largest eigenvector lets the quotient settle on a lower eigenvalue. What the Nitsche
/// parameter needs of the value λ is that 2λ exceeds every eigenvalue (`cell.rs`), and that is
/// checked: 2λ I − S is factored, which succeeds when it is positive definite and fails when
/// an eigenvalue of S exceeds 2λ (the Cholesky factorization is backward stable, N. J. Higham,
/// *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002, §10.1; the matrix has
/// a condition number of 2 when λ is the largest eigenvalue). Where it fails, the value is an
/// upper bound instead: the Frobenius norm, the root of the sum of the squared eigenvalues.
/// The bound can be well above the eigenvalue (up to √r times), so it is the last resort and
/// never the value of an iteration that only ran out of steps. `None` when a number on the
/// way is not finite.
fn largest_of(mut s: Vec<f64>, r: usize, mut y: Vec<f64>) -> Option<(f64, Estimate)> {
    if r == 0 || s.len() != r * r || y.len() != r {
        return Some((0.0, Estimate::Settled));
    }
    // S is scaled by the power of two that takes its largest entry to between 1 and 2. That is
    // exact, so the iteration takes the steps it would take on S itself, and no square or sum
    // on the way overflows or underflows whatever the size of the eigenvalue.
    let scale = to_unit_binade(s.iter().fold(0.0, |largest: f64, x| largest.max(x.abs())));
    s.iter_mut().for_each(|x| *x *= scale);
    let unscaled = |value: f64, estimate: Estimate| {
        let value = value / scale;
        value.is_finite().then_some((value, estimate))
    };
    // The Frobenius norm: the upper bound, and zero for the matrix of zeros alone.
    let bound = |s: &[f64]| {
        let norm = dot(s, s).sqrt();
        unscaled(norm, if norm > 0.0 { Estimate::Bound } else { Estimate::Settled })
    };
    let mut lambda = 0.0;
    let mut estimate = Estimate::Unsettled;
    let mut z = vec![0.0; r];
    for _ in 0..MAX_ITERATIONS {
        for (zi, row) in z.iter_mut().zip(s.chunks_exact(r)) {
            *zi = dot(row, &y);
        }
        let next = dot(&y, &z);
        let norm = dot(&z, &z).sqrt();
        if !next.is_finite() || !norm.is_finite() {
            return None;
        }
        if !(norm > 0.0) {
            // The matrix takes the vector to nothing: it is zero, or the vector holds nothing
            // of what it is not.
            return bound(&s);
        }
        for (yi, zi) in y.iter_mut().zip(&z) {
            *yi = zi / norm;
        }
        let converged = (next - lambda).abs() <= CONVERGED * next.abs();
        lambda = next;
        if converged {
            estimate = Estimate::Settled;
            break;
        }
    }
    let lambda = lambda.max(0.0);
    let mut above: Vec<f64> = s.iter().map(|x| -x).collect();
    for i in 0..r {
        above[i * r + i] += 2.0 * lambda;
    }
    if cholesky(&mut above, r) { unscaled(lambda, estimate) } else { bound(&s) }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The null space of BᵀB is that of B. With two rows of four numbers it has two vectors,
    /// each with a one in a place of its own and nothing in the other's; with the rows of the
    /// unit matrix added it has none; and of the matrix of nothing it is every unit vector.
    #[test]
    fn the_null_space_of_a_matrix_that_lacks_rank() {
        let rows = [[1.0, 2.0, -1.0, 0.5], [0.0, 1.0, 3.0, -2.0]];
        let gram = |rows: &[[f64; 4]]| -> Vec<f64> { (0..16).map(|at| rows.iter().map(|row| row[at / 4] * row[at % 4]).sum()).collect() };
        let free = null_space(&gram(&rows), 4, 0.0).unwrap();
        assert_eq!(free.len(), 2);
        for vector in &free {
            for row in rows {
                assert!(dot(&row, vector).abs() < 1e-14, "{vector:?}");
            }
            assert_eq!(vector.iter().filter(|x| **x == 1.0).count(), 1, "{vector:?}");
        }
        let own = |vector: &[f64]| vector.iter().position(|x| *x == 1.0).unwrap();
        assert_ne!(own(&free[0]), own(&free[1]));
        assert_eq!((free[0][own(&free[1])], free[1][own(&free[0])]), (0.0, 0.0));
        // Whole: nothing is free.
        let mut whole = rows.to_vec();
        whole.extend((0..4).map(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 })));
        assert!(null_space(&gram(&whole), 4, 0.0).unwrap().is_empty());
        // Entries known to be off by more than the two smallest pivots leave both free.
        let mut nearly = gram(&rows);
        nearly[0] += 1e-9;
        nearly[5] += 1e-9;
        assert!(null_space(&nearly, 4, 0.0).unwrap().is_empty());
        assert_eq!(null_space(&nearly, 4, 1e-8).unwrap().len(), 2);
        // Nothing at all: every motion is free. And what is no matrix is refused.
        let free = null_space(&[0.0; 9], 3, 0.0).unwrap();
        assert_eq!(free, vec![vec![1.0, 0.0, 0.0], vec![0.0, 1.0, 0.0], vec![0.0, 0.0, 1.0]]);
        assert!(null_space(&[], 0, 0.0).unwrap().is_empty());
        assert!(null_space(&[1.0, 0.0, 0.0], 2, 0.0).is_none());
        assert!(null_space(&[f64::NAN], 1, 0.0).is_none());
        assert!(null_space(&[1.0], 1, f64::NAN).is_none());
    }

    #[test]
    fn cholesky_and_the_largest_eigenvalue_of_a_pencil() {
        // B = diag(1, 4, 9), H = diag(2, 4, 27): eigenvalues 2, 1, 3.
        let mut b = vec![1.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 9.0];
        let h = vec![2.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 27.0];
        assert!(cholesky(&mut b, 3));
        let eigenvalue = |h: &[f64], l: &[f64]| {
            let (value, estimate) = largest_eigenvalue(h, l, 3).unwrap();
            assert_eq!(estimate, Estimate::Settled);
            value
        };
        assert!((eigenvalue(&h, &b) - 3.0).abs() < 1e-7);
        // A full pencil: H = B scaled by 5 has the single eigenvalue 5.
        let full = vec![4.0, 1.0, 0.5, 1.0, 3.0, 0.2, 0.5, 0.2, 2.0];
        let scaled: Vec<f64> = full.iter().map(|x| 5.0 * x).collect();
        let mut l = full.clone();
        assert!(cholesky(&mut l, 3));
        assert!((eigenvalue(&scaled, &l) - 5.0).abs() < 1e-9);
        // A matrix of rank one, u uᵀ with u = (1, 2, 2), against the identity: |u|² = 9.
        let u = [1.0, 2.0, 2.0];
        let outer: Vec<f64> = u.iter().flat_map(|a| u.iter().map(move |b| a * b)).collect();
        let factor = low_rank_factor(&outer, 3);
        assert_eq!(factor.len(), 3, "rank one: {factor:?}");
        assert!(factor.iter().zip(&u).all(|(f, x)| (f - x).abs() < 1e-15));
        let mut identity = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        assert!(cholesky(&mut identity, 3));
        assert!((eigenvalue(&outer, &identity) - 9.0).abs() < 1e-12);
        // The factor of a full matrix gives it back.
        let factor = low_rank_factor(&full, 3);
        assert_eq!(factor.len(), 9);
        for i in 0..3 {
            for j in 0..3 {
                let sum: f64 = (0..3).map(|k| factor[k * 3 + i] * factor[k * 3 + j]).sum();
                assert!((sum - full[i * 3 + j]).abs() < 1e-14);
            }
        }
        assert!(low_rank_factor(&[0.0; 9], 3).is_empty() && low_rank_factor(&[1.0], 3).is_empty());
        // Not positive definite, a zero pencil and wrong sizes are refused without a panic.
        assert!(!cholesky(&mut [1.0, 2.0, 2.0, 1.0], 2));
        assert!(!cholesky(&mut [1.0, 2.0, 2.0], 2));
        assert_eq!(largest_eigenvalue(&[0.0; 9], &l, 3), Some((0.0, Estimate::Settled)));
        assert_eq!(largest_eigenvalue(&[1.0], &l, 3), Some((0.0, Estimate::Settled)));
        // The largest numbers there are: the eigenvalue, or none where it is past them.
        let huge = largest_eigenvalue(&[f64::MAX, 0.0, 0.0, 0.0, f64::MAX, 0.0, 0.0, 0.0, f64::MAX], &identity, 3);
        assert!(huge.is_none_or(|(value, _)| value > 1e308 && value.is_finite()), "{huge:?}");
        assert_eq!(largest_of(vec![f64::NAN, 0.0, 0.0, 1.0], 2, start(2)), None);
        assert_eq!(largest_of(vec![f64::INFINITY, 0.0, 0.0, 1.0], 2, start(2)), None);
        assert_eq!(largest_of(vec![0.0; 4], 2, start(2)), Some((0.0, Estimate::Settled)));
    }

    /// Two eigenvalues a thousandth apart: the quotient is still moving when the iterations are
    /// used up, which the result says, and it is within a thousandth of the eigenvalue from
    /// below.
    #[test]
    fn an_iteration_that_uses_its_steps_up_says_so() {
        let mut identity = vec![1.0, 0.0, 0.0, 1.0];
        assert!(cholesky(&mut identity, 2));
        // The eigenvalues 1 and 0.999, and 2 and 1.998.
        for (h, largest) in [(vec![1.0, 0.0, 0.0, 0.999], 1.0), (vec![1.999, 0.001, 0.001, 1.999], 2.0)] {
            let (value, estimate) = largest_eigenvalue(&h, &identity, 2).unwrap();
            assert_eq!(estimate, Estimate::Unsettled);
            assert!(value <= largest * (1.0 + 1e-12) && value > 0.999 * largest, "{value} of {largest}");
        }
    }

    /// A start that holds nothing of the largest eigenvector, here the first axis for a diagonal
    /// matrix: the quotient is the first entry at once. Where twice that is below the largest
    /// eigenvalue, the value is the upper bound instead, the Frobenius norm.
    #[test]
    fn a_quotient_below_half_the_eigenvalue_is_replaced_by_a_bound() {
        let along_first = || vec![1.0, 0.0];
        let (value, estimate) = largest_of(vec![1.0, 0.0, 0.0, 4.0], 2, along_first()).unwrap();
        assert_eq!(estimate, Estimate::Bound);
        assert!((value - 17f64.sqrt()).abs() < 1e-12, "{value}");
        // The matrix takes the start to nothing and is not zero: the quotient would be zero.
        assert_eq!(largest_of(vec![0.0, 0.0, 0.0, 4.0], 2, along_first()), Some((4.0, Estimate::Bound)));
        // A quotient that is more than half the largest eigenvalue stays: twice it exceeds
        // the eigenvalue, which is what is asked of it, also where it is a lower eigenvalue.
        assert_eq!(largest_of(vec![3.0, 0.0, 0.0, 4.0], 2, along_first()), Some((3.0, Estimate::Settled)));
        // From the solver's start the same matrices have their eigenvalue.
        for first in [0.0, 1.0, 3.0] {
            let (value, estimate) = largest_of(vec![first, 0.0, 0.0, 4.0], 2, start(2)).unwrap();
            assert_eq!(estimate, Estimate::Settled);
            assert!((value - 4.0).abs() < 1e-7, "{value}");
        }
        assert_eq!(largest_of(vec![1.0], 1, Vec::new()), Some((0.0, Estimate::Settled)));
    }

    /// Eigenvalues whose squares no number holds: the matrix is scaled before the iteration,
    /// so the value is found and the pencil is not taken for a singular one.
    #[test]
    fn the_eigenvalue_of_a_very_large_or_very_small_pencil_is_found() {
        for size in [1e160, 1e-160, 1e-300] {
            let (value, estimate) = largest_eigenvalue(&[size], &[1.0], 1).unwrap();
            assert_eq!(estimate, Estimate::Settled);
            assert!((value - size).abs() < 1e-12 * size, "{value} of {size}");
            let (value, _) = largest_of(vec![size, 0.0, 0.0, 0.5 * size], 2, start(2)).unwrap();
            assert!((value - size).abs() < 1e-7 * size, "{value} of {size}");
        }
        assert_eq!(to_unit_binade(3.0), 0.5);
        assert_eq!(to_unit_binade(-0.3), 4.0);
        for x in [f64::MAX, f64::MIN_POSITIVE, 5e-324] {
            let scaled = x * to_unit_binade(x);
            assert!(scaled.is_finite() && scaled > 0.0 && (scaled * scaled).is_finite() && scaled * scaled > 0.0, "{x}");
        }
        // Zero and what is not finite get a power of two all the same, and no panic.
        for x in [0.0, f64::INFINITY, f64::NAN] {
            assert!(to_unit_binade(x) > 0.0 && to_unit_binade(x).is_finite(), "{x}");
        }
    }
}
