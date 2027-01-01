//! Brittle fracture with a damage field in place of the crack surface (the phase-field method).
//!
//! B. Bourdin, G. A. Francfort, J.-J. Marigo ("Numerical experiments in revisited brittle
//! fracture", *J. Mech. Phys. Solids* 48:797–826, 2000) spread Griffith's crack over a length l: a
//! damage d, 0 in whole material and 1 in the crack, minimises with the displacements
//!
//! ```text
//! ∫ [(1 − d)² + κ] ψ(ε) dV + ∫ Gc/(2l) (d² + l² |∇d|²) dV
//! ```
//!
//! whose second integral tends to Gc times the crack's area as l goes to zero. κ is a small
//! remaining stiffness, so a severed part does not float.
//!
//! What drives the damage is only the part of the energy that opens a crack, from the principal
//! strains εᵢ (C. Miehe, M. Hofacker, F. Welschinger, "A phase field model for rate-independent
//! crack propagation", *Comput. Methods Appl. Mech. Engrg* 199:2765–2778, 2010):
//!
//! ```text
//! ψ± = ½ λ ⟨tr ε⟩±² + μ Σ ⟨εᵢ⟩±²,    H = the largest ψ⁺ so far
//! ```
//!
//! H instead of ψ⁺ keeps a crack from healing. The stress is (1 − d)² C ε, except where
//! ψ⁺ < ψ⁻: there the crack is closed and carries the whole stress (the hybrid form of
//! M. Ambati, T. Gerasimov, L. De Lorenzis, "A review on phase-field models of brittle fracture
//! and a new fast hybrid formulation", *Comput. Mech.* 55:383–405, 2015). Both problems are then
//! linear and symmetric, each with the other's field held:
//!
//! ```text
//! ∇·([(1 − d)² + κ] C ε) = 0,    (Gc/l + 2H) d − Gc l ∇²d = 2H
//! ```
//!
//! The damage uses the element's own shape functions and integration points ([`crate::graded`]).

use crate::Result;
use crate::dense::Matrix;
use crate::graded::{Graded, dot};

/// κ, the part of the stiffness a crack keeps: far below what the damage field resolves, far
/// above round-off.
pub const RESIDUAL: f64 = 1e-7;

/// What the crack costs: the toughness Gc (energy per area) and the length l it is spread over.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Toughness {
    pub energy: f64,
    pub length: f64,
}

/// (1 − d)² + κ at a point of damage `d`, or 1 where the crack is closed.
pub fn kept(d: f64, closed: bool) -> f64 {
    if closed {
        return 1.0;
    }
    let whole = 1.0 - d.clamp(0.0, 1.0);
    whole * whole + RESIDUAL
}

/// The damage equation's matrix and right side for the driving energy `history` at each point.
///
/// Under a load a severed part moves until κ holds it, and H then grows by orders of magnitude while d
/// stays 1. What drives d is taken to be at most 1/κ of what holds it back, Gc/l + Gc l |∇N|²: past
/// that d is within κ of 1 whatever H is, and a larger H would only drown the rest of the matrix.
pub fn damage(e: &Graded<'_>, t: &Toughness, history: &[f64]) -> Result<(Matrix, Vec<f64>)> {
    let n = e.nodes();
    let (mut k, mut f) = (Matrix::zeros(n), vec![0.0; n]);
    e.each(|p, at| {
        let gradients: Vec<[f64; 3]> = at.columns.iter().map(|c| e.gradient(c)).collect();
        let steepest = gradients.iter().map(|g| dot(g, g)).fold(0.0, f64::max);
        let most = t.energy * (1.0 / t.length + t.length * steepest) / RESIDUAL;
        let drive = (2.0 * history.get(p).copied().unwrap_or(0.0)).min(most);
        let (local, spread) = (at.dv * (t.energy / t.length + drive), at.dv * t.energy * t.length);
        for (i, (ni, gi)) in at.shape.iter().zip(&gradients).enumerate() {
            if let Some(f) = f.get_mut(i) {
                *f += at.dv * drive * ni;
            }
            for (j, (nj, gj)) in at.shape.iter().zip(&gradients).enumerate().skip(i) {
                let v = local * (ni * nj) + spread * dot(gi, gj);
                k.add(i, j, v);
                if i != j {
                    k.add(j, i, v);
                }
            }
        }
    })?;
    Ok((k, f))
}

/// The energy the crack has taken, ∫ Gc/(2l) (d² + l² |∇d|²) dV.
pub fn surface(e: &Graded<'_>, t: &Toughness, damage: &[f64]) -> Result<f64> {
    let mut out = 0.0;
    e.each(|_, at| {
        let d = dot(&at.shape, damage);
        let slope = [0, 1, 2].map(|k| at.columns.iter().zip(damage).map(|(c, d)| e.gradient(c)[k] * d).sum::<f64>());
        out += at.dv * t.energy * 0.5 * (d * d / t.length + t.length * dot(&slope, &slope));
    })?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::isotropic;
    use fieldcraft_model::ElementKind;

    const CUBE: [[f64; 3]; 8] =
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
    const GC: Toughness = Toughness { energy: 3.0, length: 0.5 };

    fn close(got: f64, want: f64) {
        assert!((got - want).abs() <= 1e-10 * want.abs().max(1.0), "{got} against {want}");
    }

    #[test]
    fn a_crack_keeps_only_the_residual_until_it_is_shut() {
        close(kept(0.0, false), 1.0 + RESIDUAL);
        close(kept(0.5, false), 0.25 + RESIDUAL);
        for d in [1.0, 1.1] {
            assert_eq!((kept(d, false), kept(d, true)), (RESIDUAL, 1.0));
        }
    }

    /// However large the energy past a break, the matrix stays within 1/κ of what holds the damage
    /// back, and the damage it gives is 1 to within κ.
    #[test]
    fn a_runaway_energy_leaves_the_equation_solvable() {
        let d = isotropic(10.0, 0.25).unwrap();
        let corners = [CUBE[0], CUBE[1], CUBE[3], CUBE[4]];
        let e = Graded::new(ElementKind::Tet4, &corners, None, &d).unwrap();
        let (k, f) = damage(&e, &GC, &[1e30]).unwrap();
        let (least, _) = damage(&e, &GC, &[0.0]).unwrap();
        assert!(k.get(0, 0) <= 1.1 * least.get(0, 0) / RESIDUAL, "{}", k.get(0, 0));
        for (got, want) in k.mul_vec(&[1.0; 4]).iter().zip(&f) {
            assert!((got / want - 1.0).abs() <= RESIDUAL, "{got} against {want}");
        }
    }

    /// An even damage solves its equation where its gradient vanishes: d = 2H/(Gc/l + 2H).
    #[test]
    fn an_even_damage_balances_its_energy() {
        let d = isotropic(10.0, 0.25).unwrap();
        let e = Graded::new(ElementKind::Hex8, &CUBE, None, &d).unwrap();
        let drive = 1.5;
        let (k, f) = damage(&e, &GC, &[drive; 8]).unwrap();
        let even = 2.0 * drive / (GC.energy / GC.length + 2.0 * drive);
        for (got, want) in k.mul_vec(&[even; 8]).iter().zip(&f) {
            close(*got, *want);
        }
        close(surface(&e, &GC, &[even; 8]).unwrap(), GC.energy / (2.0 * GC.length) * even * even);
        // A damage of slope 1 across the cube: ∫ x² = ⅓ and |∇d|² = 1.
        let slope: Vec<f64> = CUBE.iter().map(|x| x[0]).collect();
        close(surface(&e, &GC, &slope).unwrap(), 0.5 * GC.energy * (1.0 / (3.0 * GC.length) + GC.length));
    }
}
