//! The Newton correction with the tangent of slipping contact nodes.
//!
//! A slipping node's friction traction is `t = μ p t̂` (Coulomb), so it changes with the contact
//! pressure too: per node, the consistent tangent has the term
//!
//! ```text
//!   u_A ⊗ v_A,   u_A = μ B_Aᵀ t̂_A,   v_A = (ε_A / A_A) ∂g̃_A/∂x = −∂p_A/∂x,
//! ```
//!
//! which is not symmetric (P. Wriggers, *Computational Contact Mechanics*, 2nd ed., Springer 2006,
//! ch. 5 and 10; J. C. Simo, T. A. Laursen, *An augmented Lagrangian treatment of contact problems
//! involving friction*, Computers & Structures 42(1):97–116, 1992). Left out, Newton does not settle
//! where many nodes stick while others slip, at any increment size: proportional Coulomb loading
//! from rest scales with the load.
//!
//! The rest `S` of the tangent is symmetric and factored. The correction `(S + U Vᵀ) x = b` is
//! solved through the pressures' change `w = Vᵀ x`, one unknown per slipping node:
//!
//! ```text
//!   (I + Vᵀ S⁻¹ U) w = Vᵀ S⁻¹ b,   x = S⁻¹ (b − U w)
//! ```
//!
//! by GMRES (Y. Saad, M. H. Schultz, *GMRES: a generalized minimal residual algorithm for solving
//! nonsymmetric linear systems*, SIAM J. Sci. Stat. Comput. 7(3):856–869, 1986). It ends after at
//! most as many iterations as nodes slip, each with one solve by the factor of `S`, and keeps no
//! dense matrix of that order.

use crate::Result;
use crate::constraints::Reduction;
use crate::contact::PressureCoupling;
use crate::ldlt::Symmetric;

use super::coupling::TangentPrep;

/// The largest number of GMRES iterations: a correction solved less exactly is a Newton step still.
pub(super) const MAX_ITERATIONS: usize = 100;
/// The residual, relative to the right-hand side, the correction is solved to: far below the
/// reduction one Newton iteration brings.
const TOLERANCE: f64 = 1e-10;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The symmetric tangent `S`, by its factor and its rotation corrections, and the slipping nodes'
/// terms.
struct Tangent<'a> {
    red: &'a Reduction,
    factor: &'a Symmetric,
    prep: &'a TangentPrep,
    terms: &'a [&'a PressureCoupling],
}

impl Tangent<'_> {
    /// `Vᵀ x` of a correction over the free equations.
    fn pressures(&self, x: &[f64]) -> Vec<f64> {
        let full = self.red.expand(x, false);
        self.terms.iter().map(|t| t.pressure.iter().map(|(d, v)| v * full.get(*d).copied().unwrap_or(0.0)).sum()).collect()
    }

    /// `S⁻¹ U w`.
    fn forces(&self, w: &[f64], dofs: usize) -> Result<Vec<f64>> {
        let mut full = vec![0.0; dofs];
        for (t, w) in self.terms.iter().zip(w) {
            for (d, u) in &t.force {
                if let Some(x) = full.get_mut(*d) {
                    *x += u * w;
                }
            }
        }
        let mut x = self.red.restrict(&full);
        self.prep.solve(self.factor, &mut x)?;
        Ok(x)
    }
}

/// Solve `(S + U Vᵀ) x = b` in place, and whether it met [`TOLERANCE`]; `dofs` is the number of
/// degrees of freedom.
pub(super) fn solve(
    red: &Reduction,
    factor: &Symmetric,
    prep: &TangentPrep,
    terms: &[&PressureCoupling],
    dofs: usize,
    b: &mut [f64],
) -> Result<bool> {
    prep.solve(factor, b)?;
    if terms.is_empty() {
        return Ok(true);
    }
    let tangent = Tangent { red, factor, prep, terms };
    let rhs = tangent.pressures(b);
    let (w, met) = gmres(&rhs, |w| {
        let mut out = tangent.pressures(&tangent.forces(w, dofs)?);
        out.iter_mut().zip(w).for_each(|(o, w)| *o += w);
        Ok(out)
    })?;
    let x = tangent.forces(&w, dofs)?;
    b.iter_mut().zip(&x).for_each(|(b, x)| *b -= x);
    Ok(met)
}

/// `w` with `A w = rhs`, `apply` giving `A` times a vector, and whether its residual met
/// [`TOLERANCE`]: GMRES from zero with modified Gram–Schmidt and Givens rotations.
fn gmres(rhs: &[f64], apply: impl Fn(&[f64]) -> Result<Vec<f64>>) -> Result<(Vec<f64>, bool)> {
    // Over its largest entry, so that the squares of a very small or large one stay in range.
    let largest = rhs.iter().fold(0.0f64, |m, x| if x.is_nan() || m.is_nan() { f64::NAN } else { m.max(x.abs()) });
    if !(largest > 0.0 && largest.is_finite()) {
        return Ok((vec![0.0; rhs.len()], largest == 0.0));
    }
    let scaled: Vec<f64> = rhs.iter().map(|x| x / largest).collect();
    let size = dot(&scaled, &scaled).sqrt();
    let mut basis: Vec<Vec<f64>> = vec![scaled.iter().map(|x| x / size).collect()];
    // The columns of the triangular factor, the rotations and the rotated right-hand side.
    let (mut columns, mut rotations, mut g): (Vec<Vec<f64>>, Vec<(f64, f64)>, Vec<f64>) = (Vec::new(), Vec::new(), vec![size]);
    for _ in 0..MAX_ITERATIONS.min(rhs.len()) {
        fieldcraft_model::progress::check().map_err(crate::Error::from)?;
        let Some(last) = basis.last() else { break };
        let mut next = apply(last)?;
        let mut h: Vec<f64> = Vec::with_capacity(basis.len() + 1);
        for v in &basis {
            let c = dot(v, &next);
            next.iter_mut().zip(v).for_each(|(x, v)| *x -= c * v);
            h.push(c);
        }
        let length = dot(&next, &next).sqrt();
        for (i, (c, s)) in rotations.iter().enumerate() {
            if let [a, b] = h.get_mut(i..i + 2).unwrap_or_default() {
                (*a, *b) = (c * *a + s * *b, c * *b - s * *a);
            }
        }
        let Some(diagonal) = h.last_mut() else { break };
        let radius = libm::hypot(*diagonal, length);
        if !(radius > 0.0 && radius.is_finite()) {
            break;
        }
        let (c, s) = (*diagonal / radius, length / radius);
        *diagonal = radius;
        rotations.push((c, s));
        columns.push(h);
        let residual = g.last().copied().unwrap_or(0.0);
        if let Some(x) = g.last_mut() {
            *x = c * residual;
        }
        g.push(-s * residual);
        if (s * residual).abs() <= TOLERANCE * size || length <= 0.0 {
            break;
        }
        basis.push(next.iter().map(|x| x / length).collect());
    }
    let met = g.last().is_some_and(|x| x.abs() <= TOLERANCE * size);
    // Back substitution, then the combination of the basis.
    let mut y = vec![0.0; columns.len()];
    for i in (0..columns.len()).rev() {
        let known: f64 = columns.iter().zip(&y).skip(i + 1).map(|(column, y)| column.get(i).copied().unwrap_or(0.0) * y).sum();
        let pivot = columns.get(i).and_then(|c| c.get(i)).copied().unwrap_or(1.0);
        if let Some(slot) = y.get_mut(i) {
            *slot = (g.get(i).copied().unwrap_or(0.0) - known) / pivot;
        }
    }
    let mut out = vec![0.0; rhs.len()];
    for (v, y) in basis.iter().zip(&y) {
        out.iter_mut().zip(v).for_each(|(x, v)| *x += y * v);
    }
    out.iter_mut().for_each(|x| *x *= largest);
    Ok((out, met))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A matrix far from symmetric, solved to round-off within as many iterations as unknowns, and
    /// a zero right-hand side.
    #[test]
    fn gmres_solves_an_unsymmetric_system() {
        let n = 12;
        let a = |i: usize, j: usize| match (i, j) {
            (i, j) if i == j => 1.0,
            (i, j) if j > i => 0.4 / (j - i) as f64,
            (i, j) => -0.1 * ((i * j) as f64).sin(),
        };
        let times = |x: &[f64]| -> Vec<f64> { (0..n).map(|i| (0..n).map(|j| a(i, j) * x[j]).sum()).collect() };
        let want: Vec<f64> = (0..n).map(|i| 1e6 * (i as f64 - 4.5)).collect();
        let (got, met) = gmres(&times(&want), |x| Ok(times(x))).unwrap();
        assert!(met && got.iter().zip(&want).all(|(a, b)| (a - b).abs() < 1.0), "{got:?}");
        // As exactly with numbers whose squares are out of range.
        for scale in [1e-170, 1e160] {
            let small: Vec<f64> = want.iter().map(|x| x * scale).collect();
            let (got, met) = gmres(&times(&small), |x| Ok(times(x))).unwrap();
            assert!(met && got.iter().zip(&small).all(|(a, b)| (a / scale - b / scale).abs() < 1.0), "{got:?}");
        }
        assert!(!gmres(&[1.0, f64::NAN], |x| Ok(x.to_vec())).unwrap().1);
        assert_eq!(gmres(&vec![0.0; n], |x| Ok(times(x))).unwrap(), (vec![0.0; n], true));
        // A singular one ends, with finite numbers, and says that it did not get there.
        let (x, met) = gmres(&want, |x| Ok(vec![0.0; x.len()])).unwrap();
        assert!(!met && x.iter().all(|x| x.is_finite()));
    }
}
