//! Small dense symmetric matrices kept as their lower triangle, row by row (row i starts at
//! i (i + 1) / 2): the Cholesky factor of one and the two substitutions with it. The blocks of
//! the iteration ([`crate::schwarz`]) and the unknowns a cell has to itself
//! ([`crate::condense`]) are solved with them, in half the memory of the square.

/// The entries of the lower triangle of a matrix of `n` rows.
pub(crate) fn entries(n: usize) -> usize {
    n.saturating_mul(n.saturating_add(1)) / 2
}

/// Factor the symmetric positive definite matrix whose lower triangle is `a`, in place:
/// A = L Lᵀ. False when a pivot is no more than `tolerance` times the diagonal entry of its
/// row in A (with a `tolerance` of 0: when it is not positive), or `a` is not the triangle of
/// `n` rows.
pub(crate) fn cholesky(a: &mut [f64], n: usize, tolerance: f64) -> bool {
    if a.len() != entries(n) {
        return false;
    }
    for i in 0..n {
        let row = i * (i + 1) / 2;
        let (done, rest) = a.split_at_mut(row);
        let Some(own) = rest.get_mut(..i + 1) else { return false };
        for j in 0..i {
            let other = j * (j + 1) / 2;
            let Some(entries) = done.get(other..other + j + 1) else { return false };
            let Some((diagonal, before)) = entries.split_last() else { return false };
            let sum: f64 = before.iter().zip(own.iter()).map(|(x, y)| x * y).sum();
            if let Some(slot) = own.get_mut(j) {
                *slot = (*slot - sum) / diagonal;
            }
        }
        let Some((diagonal, before)) = own.split_last_mut() else { return false };
        let pivot = *diagonal - before.iter().map(|x| x * x).sum::<f64>();
        if !(pivot > tolerance * diagonal.abs()) || !pivot.is_finite() {
            return false;
        }
        *diagonal = pivot.sqrt();
    }
    true
}

/// `x` = L⁻¹ `x`, row by row. Nothing is done for an `l` that is not the triangle of as many
/// rows as `x` has.
fn forward(l: &[f64], x: &mut [f64]) {
    if l.len() != entries(x.len()) {
        return;
    }
    for i in 0..x.len() {
        let row = i * (i + 1) / 2;
        let (Some(entries), Some((done, rest))) = (l.get(row..row + i + 1), x.split_at_mut_checked(i)) else { return };
        let Some((diagonal, before)) = entries.split_last() else { return };
        let sum: f64 = before.iter().zip(done.iter()).map(|(a, b)| a * b).sum();
        if let Some(slot) = rest.first_mut() {
            *slot = (*slot - sum) / diagonal;
        }
    }
}

/// `x` = L⁻ᵀ `x`: the last unknown first, each taken out of those before it. Nothing is done
/// for an `l` that is not the triangle of as many rows as `x` has.
fn backward(l: &[f64], x: &mut [f64]) {
    if l.len() != entries(x.len()) {
        return;
    }
    for i in (0..x.len()).rev() {
        let row = i * (i + 1) / 2;
        let (Some(entries), Some((before, rest))) = (l.get(row..row + i + 1), x.split_at_mut_checked(i)) else { return };
        let (Some((diagonal, above)), Some(slot)) = (entries.split_last(), rest.first_mut()) else { return };
        *slot /= diagonal;
        let value = *slot;
        for (target, a) in before.iter_mut().zip(above) {
            *target -= a * value;
        }
    }
}

/// `x` = A⁻¹ `x`, for the factor `l` of A.
pub(crate) fn solve(l: &[f64], x: &mut [f64]) {
    forward(l, x);
    backward(l, x);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A = B Bᵀ + 4 I for a B of our own: its entry (i, j).
    fn entry(n: usize, i: usize, j: usize) -> f64 {
        let b = |i: usize, k: usize| libm::sin(((i * n + k) * (i * n + k)) as f64 * 0.37);
        (0..n).map(|k| b(i, k) * b(j, k)).sum::<f64>() + if i == j { 4.0 } else { 0.0 }
    }

    fn triangle(n: usize) -> Vec<f64> {
        (0..n).flat_map(|i| (0..=i).map(move |j| entry(n, i, j))).collect()
    }

    #[test]
    fn a_factor_solves_its_matrix() {
        let n = 7;
        let mut l = triangle(n);
        assert_eq!(l.len(), entries(n));
        assert!(cholesky(&mut l, n, 0.0));
        // L Lᵀ is the matrix.
        for i in 0..n {
            for j in 0..=i {
                let product: f64 = (0..=j).map(|k| l[i * (i + 1) / 2 + k] * l[j * (j + 1) / 2 + k]).sum();
                assert!((product - entry(n, i, j)).abs() < 1e-13, "({i}, {j}): {product}");
            }
        }
        // A x = b for a known x.
        let x: Vec<f64> = (0..n).map(|i| 1.5 - i as f64).collect();
        let mut b: Vec<f64> = (0..n).map(|i| (0..n).map(|j| entry(n, i, j) * x[j]).sum()).collect();
        solve(&l, &mut b);
        for (found, wanted) in b.iter().zip(&x) {
            assert!((found - wanted).abs() < 1e-13, "{found} against {wanted}");
        }
    }

    #[test]
    fn what_is_not_positive_or_not_a_triangle_is_refused() {
        // A pivot that is nothing, one that is negative and one that is no number.
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let mut a = vec![1.0, 0.5, 1.0, 0.0, 0.0, bad];
            assert!(!cholesky(&mut a, 3, 0.0), "{bad}");
        }
        // 1 − 2² is negative at the second pivot.
        assert!(!cholesky(&mut [1.0, 2.0, 1.0], 2, 0.0));
        // A pivot that is positive and small beside its diagonal entry: 1 − (1 − 2⁻⁴⁰)² is
        // about 2⁻³⁹, which is refused by a tolerance above it and by none below.
        let nearly = 1.0 - libm::scalbn(1.0, -40);
        assert!(cholesky(&mut [1.0, nearly, 1.0], 2, 0.0));
        assert!(cholesky(&mut [1.0, nearly, 1.0], 2, libm::scalbn(1.0, -40)));
        assert!(!cholesky(&mut [1.0, nearly, 1.0], 2, libm::scalbn(1.0, -38)));
        // Not the triangle of that many rows.
        assert!(!cholesky(&mut [1.0, 0.0], 2, 0.0));
        assert!(cholesky(&mut [], 0, 0.0));
        // The substitutions leave the unknowns of a triangle of another size alone.
        let mut x = [3.0, 4.0];
        solve(&[1.0], &mut x);
        assert_eq!(x, [3.0, 4.0]);
        // The largest size has a count and does not overflow.
        assert_eq!(entries(usize::MAX), usize::MAX / 2);
    }
}
