//! Fixed points x = G(x) by residual mixing: Anderson's extrapolation with steps cut back when they
//! do not help.
//!
//! With r(x) = G(x) − x, the next iterate is x + r less the combination of the last few changes
//! (Δx, Δr) that best explains r in the least-squares sense (D. G. Anderson, *Iterative procedures
//! for nonlinear integral equations*, J. ACM 12:547–560, 1965; H. F. Walker, P. Ni, *Anderson
//! acceleration for fixed-point iterations*, SIAM J. Numer. Anal. 49:1715–1735, 2011, eq. 2.2). The
//! changes are kept as pairs with orthonormal Δr (modified Gram–Schmidt, newest first), so the
//! combination needs no matrix. Every iterate is an affine combination of earlier x and G(x):
//! whatever linear condition those meet, it meets.
//!
//! A step whose residual is larger than the best so far, or at which G cannot be computed, is
//! taken back: the history is dropped and half the length is tried along the plain residual. For
//! a G that opposes its cause (its derivative has no positive part) a short enough such step always
//! reduces the residual, whether or not the plain iteration converges.

/// The changes kept.
const DEPTH: usize = 5;

/// An iterate, its residual and the residual's size.
struct Point {
    x: Vec<f64>,
    residual: Vec<f64>,
    size: f64,
}

/// The state of one fixed-point iteration.
pub(crate) struct Mixing {
    best: Option<Point>,
    /// The last changes (Δx, Δr), oldest first.
    changes: Vec<(Vec<f64>, Vec<f64>)>,
    /// The share of the plain residual the last cut-back step took.
    share: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// a − s b.
fn less(a: &mut [f64], s: f64, b: &[f64]) {
    a.iter_mut().zip(b).for_each(|(a, b)| *a -= s * b);
}

fn difference(a: &[f64], b: &[f64]) -> Vec<f64> {
    a.iter().zip(b).map(|(a, b)| a - b).collect()
}

impl Mixing {
    pub fn new() -> Mixing {
        Mixing { best: None, changes: Vec::new(), share: 1.0 }
    }

    /// The next iterate after G(`x`) = `image`; `None` when they differ by at most `tolerance` in
    /// the Euclidean norm.
    pub fn next(&mut self, x: Vec<f64>, image: &[f64], tolerance: f64) -> Option<Vec<f64>> {
        let residual = difference(image, &x);
        let size = dot(&residual, &residual).sqrt();
        if size <= tolerance {
            return None;
        }
        if !size.is_finite() || self.best.as_ref().is_some_and(|b| size > b.size) {
            return Some(self.back());
        }
        if let Some(b) = &self.best {
            self.changes.push((difference(&x, &b.x), difference(&residual, &b.residual)));
            if self.changes.len() > DEPTH {
                self.changes.remove(0);
            }
            self.share = 1.0;
        }
        let mut next: Vec<f64> = x.iter().zip(&residual).map(|(x, r)| x + r).collect();
        let mut basis: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(self.changes.len());
        for (dx, dr) in self.changes.iter().rev() {
            let (mut dx, mut dr) = (dx.clone(), dr.clone());
            let before = dot(&dr, &dr).sqrt();
            for (qx, qr) in &basis {
                let along = dot(qr, &dr);
                less(&mut dx, along, qx);
                less(&mut dr, along, qr);
            }
            let after = dot(&dr, &dr).sqrt();
            // What is left of a change the newer ones already explain is round-off.
            if !(after > f64::EPSILON.sqrt() * before) {
                continue;
            }
            dx.iter_mut().chain(dr.iter_mut()).for_each(|v| *v /= after);
            let along = dot(&dr, &residual);
            less(&mut next, along, &dx);
            less(&mut next, along, &dr);
            basis.push((dx, dr));
        }
        self.best = Some(Point { x, residual, size });
        Some(next)
    }

    /// The iterate to try after one at which G could not be computed: half as far from the best one
    /// as the last cut-back step went.
    pub fn back(&mut self) -> Vec<f64> {
        self.changes.clear();
        self.share *= 0.5;
        let share = self.share;
        self.best.as_ref().map(|b| b.x.iter().zip(&b.residual).map(|(x, r)| x + share * r).collect()).unwrap_or_default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// G = b − A x with A of eigenvalues 9 and 0.5: the plain iteration diverges.
    #[test]
    fn a_fixed_point_the_plain_iteration_runs_from_is_found() {
        let image = |x: &[f64]| vec![3.0 - 4.75 * x[0] - 4.25 * x[1], 1.0 - 4.25 * x[0] - 4.75 * x[1]];
        let (mut mixing, mut x, mut passes) = (Mixing::new(), vec![0.0, 0.0], 0);
        while let Some(next) = mixing.next(x.clone(), &image(&x), 1e-12) {
            (x, passes) = (next, passes + 1);
            assert!(passes < 30, "{x:?}");
        }
        // (I + A) x = b.
        let det = 5.75 * 5.75 - 4.25 * 4.25;
        let exact = [(5.75 * 3.0 - 4.25) / det, (5.75 - 4.25 * 3.0) / det];
        assert!((x[0] - exact[0]).abs() < 1e-11 && (x[1] - exact[1]).abs() < 1e-11, "{x:?} vs {exact:?}");
    }

    /// G(x) = 2 − tan x cannot be computed from π/2 on (here: refused); the root of x + tan x = 2.
    #[test]
    fn a_step_to_where_the_function_ends_is_cut_back() {
        let (mut mixing, mut x, mut refused, mut passes) = (Mixing::new(), vec![0.0], 0, 0);
        loop {
            passes += 1;
            assert!(passes < 60, "{x:?}");
            if x[0] >= std::f64::consts::FRAC_PI_2 {
                refused += 1;
                x = mixing.back();
                continue;
            }
            match mixing.next(x.clone(), &[2.0 - x[0].tan()], 1e-12) {
                Some(next) => x = next,
                None => break,
            }
        }
        assert!(refused > 0 && (x[0] + x[0].tan() - 2.0).abs() < 1e-11, "{refused} {x:?}");
    }
}
