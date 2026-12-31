//! Eigenvalues and eigenvectors of a small dense real matrix, symmetric or not.
//!
//! The matrix is reduced to upper Hessenberg form by Householder reflections (G. H. Golub, C. F. Van
//! Loan, *Matrix Computations*, 4th ed., Johns Hopkins 2013, §7.4.3), and that to a complex upper
//! triangular one, the Schur form A = Q T Qᴴ, by QR steps with Wilkinson shifts and deflation
//! (§7.5; J. H. Wilkinson, *The Algebraic Eigenvalue Problem*, Oxford 1965, ch. 8), in complex
//! arithmetic so that one shift serves real and complex eigenvalues alike. The eigenvalues are T's
//! diagonal; each eigenvector is back substituted from T and turned by Q (§7.6.4).
//!
//! Every transformation is unitary, so the eigenvalues are exact for a matrix within a small
//! multiple of round-off times ‖A‖ of this one; for a normal matrix (a skew-symmetric one, as an
//! undamped rotor's) their errors are no larger. Only additions, products, quotients and square
//! roots are used, so the result is the same bit for bit on every platform.

use num_complex::Complex64;

use crate::{Error, Result};

/// QR steps one eigenvalue may take. Two or three are usual; every [`EXCEPTIONAL`]th takes an
/// ad hoc shift, which breaks the rare cycles (Golub & Van Loan 2013, §7.5.2).
const MAX_STEPS: usize = 60;
const EXCEPTIONAL: usize = 10;

fn abs(z: Complex64) -> f64 {
    z.norm_sqr().sqrt()
}

/// The principal square root, by real square roots alone.
fn sqrt(z: Complex64) -> Complex64 {
    let r = abs(z);
    let re = (0.5 * (r + z.re)).max(0.0).sqrt();
    let im = (0.5 * (r - z.re)).max(0.0).sqrt();
    Complex64::new(re, if z.im < 0.0 { -im } else { im })
}

/// Reduce the row-major `a` to upper Hessenberg form; returns the accumulated reflections.
fn hessenberg(a: &mut [f64], n: usize) -> Vec<f64> {
    let mut q = vec![0.0; n * n];
    for i in 0..n {
        q[i * n + i] = 1.0;
    }
    let mut v = vec![0.0; n];
    for k in 0..n.saturating_sub(2) {
        let m = k + 1;
        let norm = (m..n).map(|i| a[i * n + k] * a[i * n + k]).sum::<f64>().sqrt();
        if norm == 0.0 {
            continue;
        }
        for i in m..n {
            v[i] = a[i * n + k];
        }
        v[m] += if v[m] >= 0.0 { norm } else { -norm };
        let length = (m..n).map(|i| v[i] * v[i]).sum::<f64>().sqrt();
        if length == 0.0 {
            continue;
        }
        for x in &mut v[m..n] {
            *x /= length;
        }
        for j in 0..n {
            let s = 2.0 * (m..n).map(|i| v[i] * a[i * n + j]).sum::<f64>();
            for i in m..n {
                a[i * n + j] -= s * v[i];
            }
        }
        for t in [&mut *a, &mut q[..]] {
            for row in t.chunks_exact_mut(n) {
                let s = 2.0 * (m..n).map(|j| row[j] * v[j]).sum::<f64>();
                for j in m..n {
                    row[j] -= s * v[j];
                }
            }
        }
        // Zero in exact arithmetic.
        for i in m + 1..n {
            a[i * n + k] = 0.0;
        }
    }
    q
}

/// The eigenvalue of the trailing 2 × 2 block at `hi` nearer its last diagonal entry.
fn wilkinson(h: &[Complex64], n: usize, hi: usize) -> Complex64 {
    let (a, b, c, d) = (h[(hi - 1) * n + hi - 1], h[(hi - 1) * n + hi], h[hi * n + hi - 1], h[hi * n + hi]);
    let half = 0.5 * (a - d);
    let root = sqrt(half * half + b * c);
    let (p, m) = (half + root, half - root);
    d + if abs(p) < abs(m) { p } else { m }
}

/// One explicit QR step with shift `mu` on the active block `lo..=hi`, applied to the whole of `h`
/// and to `q`.
fn qr_step(h: &mut [Complex64], q: &mut [Complex64], n: usize, [lo, hi]: [usize; 2], mu: Complex64) {
    for i in lo..=hi {
        h[i * n + i] -= mu;
    }
    let mut turns = Vec::with_capacity(hi - lo);
    for k in lo..hi {
        let (a, b) = (h[k * n + k], h[(k + 1) * n + k]);
        let r = (a.norm_sqr() + b.norm_sqr()).sqrt();
        let (c, s) = if r > 0.0 { (a / r, b / r) } else { (Complex64::ONE, Complex64::ZERO) };
        for j in k..n {
            let (x, y) = (h[k * n + j], h[(k + 1) * n + j]);
            h[k * n + j] = c.conj() * x + s.conj() * y;
            h[(k + 1) * n + j] = c * y - s * x;
        }
        turns.push((k, c, s));
    }
    for (k, c, s) in turns {
        let turn = |row: &mut [Complex64]| {
            let (x, y) = (row[k], row[k + 1]);
            row[k] = x * c + y * s;
            row[k + 1] = y * c.conj() - x * s.conj();
        };
        for row in h.chunks_exact_mut(n).take(k + 2) {
            turn(row);
        }
        for row in q.chunks_exact_mut(n) {
            turn(row);
        }
    }
    for i in lo..=hi {
        h[i * n + i] += mu;
    }
}

/// The eigenvalues of the row-major n × n matrix `a` with their unit eigenvectors.
pub(crate) fn eigen(a: &[f64], n: usize) -> Result<Vec<(Complex64, Vec<Complex64>)>> {
    if a.len() != n * n {
        return Err(Error::Internal("dense eigenproblem size".into()));
    }
    let norm = a.iter().map(|x| x * x).sum::<f64>().sqrt();
    if !norm.is_finite() {
        return Err(Error::Invalid("the matrix of the eigenproblem is not finite".into()));
    }
    let mut real = a.to_vec();
    let mut q: Vec<Complex64> = hessenberg(&mut real, n).into_iter().map(Complex64::from).collect();
    let mut h: Vec<Complex64> = real.into_iter().map(Complex64::from).collect();
    let small = f64::EPSILON * norm;
    let mut hi = n.saturating_sub(1);
    let mut steps = 0;
    while hi > 0 {
        let mut lo = hi;
        while lo > 0 {
            if abs(h[lo * n + lo - 1]) <= small {
                h[lo * n + lo - 1] = Complex64::ZERO;
                break;
            }
            lo -= 1;
        }
        if lo == hi {
            hi -= 1;
            steps = 0;
            continue;
        }
        steps += 1;
        if steps > MAX_STEPS {
            return Err(Error::NotConverged(format!("the QR algorithm did not find an eigenvalue of a {n} × {n} matrix in {MAX_STEPS} steps")));
        }
        let mu = if steps % EXCEPTIONAL == 0 { h[hi * n + hi] + abs(h[hi * n + hi - 1]) } else { wilkinson(&h, n, hi) };
        qr_step(&mut h, &mut q, n, [lo, hi], mu);
    }
    let mut out = Vec::with_capacity(n);
    for k in 0..n {
        let lambda = h[k * n + k];
        // (T − λ) x = 0 with x_k = 1; an equal eigenvalue is moved by the round-off it carries.
        let mut x = vec![Complex64::ZERO; k + 1];
        x[k] = Complex64::ONE;
        for i in (0..k).rev() {
            let sum: Complex64 = (i + 1..=k).map(|j| h[i * n + j] * x[j]).sum();
            let gap = h[i * n + i] - lambda;
            // A zero matrix has no round-off to move by: the floor keeps 0 / 0 out.
            // A real divisor: a complex one is squared, which takes the floor to 0.
            x[i] = if abs(gap) > small { -sum / gap } else { -sum / small.max(f64::MIN_POSITIVE) };
        }
        let mut v: Vec<Complex64> = q.chunks_exact(n).map(|row| row.iter().zip(&x).map(|(a, b)| a * b).sum()).collect();
        let length = v.iter().map(Complex64::norm_sqr).sum::<f64>().sqrt();
        if !(length.is_finite() && length > 0.0) {
            return Err(Error::NotConverged("an eigenvector is not finite".into()));
        }
        for z in &mut v {
            *z /= length;
        }
        out.push((lambda, v));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn residual(a: &[f64], n: usize, lambda: Complex64, v: &[Complex64]) -> f64 {
        let row = |i: usize| a[i * n..(i + 1) * n].iter().zip(v).map(|(x, z)| *x * *z).sum::<Complex64>() - lambda * v[i];
        (0..n).map(|i| row(i).norm_sqr()).sum::<f64>().sqrt()
    }

    /// A zero matrix has no round-off to part its equal eigenvalues by: they are 0, with finite unit vectors.
    #[test]
    fn a_zero_matrix_has_zero_eigenvalues() {
        for n in 1..4 {
            for (lambda, v) in eigen(&vec![0.0; n * n], n).unwrap() {
                assert_eq!(lambda, Complex64::ZERO);
                assert!((v.iter().map(Complex64::norm_sqr).sum::<f64>() - 1.0).abs() < 1e-12, "{v:?}");
            }
        }
    }

    /// Every pair satisfies A v = λ v to round-off, and the eigenvalues sum to the trace, for
    /// matrices of pseudo-random entries, none of them symmetric.
    #[test]
    fn pairs_satisfy_the_eigenproblem() {
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        for n in [1usize, 2, 3, 7, 40] {
            let a: Vec<f64> = (0..n * n).map(|_| next()).collect();
            let norm = a.iter().map(|x| x * x).sum::<f64>().sqrt();
            let pairs = eigen(&a, n).unwrap();
            assert_eq!(pairs.len(), n);
            for (lambda, v) in &pairs {
                assert!(residual(&a, n, *lambda, v) < 1e-12 * norm, "n {n}: {lambda}");
            }
            let trace: f64 = (0..n).map(|i| a[i * n + i]).sum();
            let sum: Complex64 = pairs.iter().map(|(l, _)| *l).sum();
            assert!(abs(sum - trace) < 1e-12 * norm * n as f64, "n {n}: {sum} vs {trace}");
        }
    }

    /// The companion matrix of (x − 1)(x − 2)(x − 3)(x² + 4) has those roots.
    #[test]
    fn a_companion_matrix_gives_the_roots() {
        // x⁵ − 6x⁴ + 15x³ − 30x² + 44x − 24.
        let c = [6.0, -15.0, 30.0, -44.0, 24.0];
        let mut a = vec![0.0; 25];
        a[..5].copy_from_slice(&c);
        for i in 1..5 {
            a[i * 5 + i - 1] = 1.0;
        }
        let found: Vec<Complex64> = eigen(&a, 5).unwrap().into_iter().map(|(l, _)| l).collect();
        for want in [(1.0, 0.0), (2.0, 0.0), (3.0, 0.0), (0.0, 2.0), (0.0, -2.0)] {
            let want = Complex64::new(want.0, want.1);
            assert!(found.iter().any(|l| abs(l - want) < 1e-10), "{want} is not in {found:?}");
        }
    }

    /// A skew-symmetric matrix with a repeated pair: ±2i twice and 0, whose vectors still satisfy it.
    #[test]
    fn a_repeated_pair_and_a_zero_come_out() {
        let mut a = vec![0.0; 25];
        for (i, j) in [(0, 1), (2, 3)] {
            a[i * 5 + j] = 2.0;
            a[j * 5 + i] = -2.0;
        }
        let pairs = eigen(&a, 5).unwrap();
        for (want, times) in [(2.0, 2), (-2.0, 2), (0.0, 1)] {
            assert_eq!(pairs.iter().filter(|(l, _)| abs(l - Complex64::new(0.0, want)) < 1e-14).count(), times, "{want}");
        }
        assert!(pairs.iter().all(|(l, v)| residual(&a, 5, *l, v) < 1e-14));
        assert!(eigen(&[f64::NAN], 1).is_err() && eigen(&[1.0], 2).is_err());
    }
}
