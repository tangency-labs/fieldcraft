//! Where a driven step's power goes on its conductors ([`crate::driven`]): the share of each
//! driven port's incident power that each conductor face turns into heat.
//!
//! **The loss of a face.** A good conductor of surface impedance Z_s = (1 + j) R_s takes, per
//! area and averaged over a period, ½ Re(E_t × H*) · n = ½ Re(1/Z_s) |E_t|² with E_t = Z_s (H × n),
//! the same as ½ R_s |H_t|² (D. M. Pozar, *Microwave Engineering*, 4th ed., Wiley 2012, §1.7,
//! eq. 1.131). E is a phasor's peak, as everywhere in the step.
//!
//! **The share.** A port's mode of amplitude a = 1 (∫ e · e dS = 1) brings in
//! 1 / (2 Z) = β ν / (2 ω μ₀), Z the mode's wave impedance (Pozar eq. 3.86), so a face's share is
//!
//! ω μ₀ Re(1/Z_s) / (β ν) ∮ |E_t|² dS = Im(j k₀ η₀ / Z_s) / (β ν) ∮ |E_t|² dS,
//!
//! the imaginary part of the face term's own coefficient over the port term's.
//!
//! **The balance is the matrix's.** With x the solution driven by a = 1 and b_q = c_qᵀ x − δ_qp,
//! the imaginary part of xᴴ A x = xᴴ b leaves the real symmetric K and M out and gives
//! Σ_q |S_qp|² + Σ_faces shares = 1 over the ports that propagate, the open faces' shares
//! included: whatever the mesh, the shares add up to 1 − Σ_q |S_qp|² but for rounding and the
//! solve's error. The sum therefore checks the integration and the factor, not the mesh; the
//! split between conductors converges with the mesh.
//!
//! **Lumped ports.** A lumped port's wave carries 1 / (2 Z_s) at a = 1, Z_s its sheet's impedance, so
//! ω μ₀ / Z_s stands in β ν's place. Its sheet also absorbs what of the tangential field is not
//! uniform over it, which no S_qp counts, so with a lumped port the shares add up to
//! 1 − Σ_q |S_qp|² less that part.
//!
//! **Quadrature.** |E_t|² is of degree 2 at order 1 and 4 at order 2, within the face rule's
//! exactness ([`crate::edges::geometry`]).

use fieldcraft_fem::nedelec::EdgeTet;
use num_complex::Complex64;

use crate::edges::{EdgeSystem, Face, Impedance, geometry, tangential_block};
use crate::{Error, Result};

/// A face of a conductor that takes power.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallFace {
    /// The element behind it and the face's number there (1-based, as in a set).
    pub element: u32,
    pub face: u8,
    /// Its conductor, by its place in [`LossyWalls::conductors`].
    pub conductor: u32,
    /// Its area, m².
    pub area: f64,
}

/// The faces of a step's good conductors.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct LossyWalls {
    /// The conductors' boundary conditions, by name. A face two of them name is the first's.
    pub conductors: Vec<String>,
    pub faces: Vec<WallFace>,
}

/// The shares of one driven port's incident power.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PortLosses {
    /// What each of [`LossyWalls::faces`] takes, in their order.
    pub faces: Vec<f64>,
    /// What leaves through the absorbing boundaries.
    pub radiated: f64,
}

/// The faces the losses are integrated on.
pub(crate) struct WallIntegrals {
    pub(crate) walls: LossyWalls,
    metal: Vec<(Face, Impedance)>,
    open: Vec<(Face, Impedance)>,
}

impl WallIntegrals {
    /// The step's conductor faces, and `open`, its absorbing ones.
    pub(crate) fn new(system: &EdgeSystem, elements: &[EdgeTet], open: Vec<(Face, Impedance)>) -> Result<WallIntegrals> {
        let mut walls = LossyWalls::default();
        let mut metal = Vec::with_capacity(system.walls.lossy.len());
        for f in &system.walls.lossy {
            let face = system.face_on(f.element, f.nodes)?;
            let e = elements.get(face.tet).ok_or_else(|| Error::Internal("a conductor face's element out of range".into()))?;
            let conductor = match walls.conductors.iter().position(|c| *c == f.condition) {
                Some(at) => at,
                None => {
                    walls.conductors.push(f.condition.clone());
                    walls.conductors.len() - 1
                }
            };
            let conductor = u32::try_from(conductor).map_err(|_| Error::Limit("too many conductors".into()))?;
            walls.faces.push(WallFace { element: f.element, face: f.face, conductor, area: geometry(e, &face, f.element)?.area });
            metal.push((face, Impedance::Metal { conductivity: f.conductivity, permeability: f.permeability }));
        }
        Ok(WallIntegrals { walls, metal, open })
    }

    /// The losses at angular frequency `omega` for each of `drives`: a port's β ν (a lumped port's ω μ₀ / Z_s) and the field it
    /// drives with a = 1 on the whole layout, or `None` where it brings no power in.
    pub(crate) fn losses(
        &self,
        system: &EdgeSystem,
        elements: &[EdgeTet],
        omega: f64,
        drives: &[Option<(f64, Vec<Complex64>)>],
    ) -> Result<Vec<Option<PortLosses>>> {
        let mut out: Vec<Option<PortLosses>> =
            drives.iter().map(|d| d.as_ref().map(|_| PortLosses { faces: Vec::with_capacity(self.metal.len()), radiated: 0.0 })).collect();
        let faces = self.metal.iter().map(|f| (f, true)).chain(self.open.iter().map(|f| (f, false)));
        for (i, ((face, impedance), metal)) in faces.enumerate() {
            if i % 1024 == 0 {
                fieldcraft_model::progress::check()?;
            }
            let (Some(t), Some(e)) = (system.tets.get(face.tet), elements.get(face.tet)) else {
                return Err(Error::Internal("a face's element out of range".into()));
            };
            let block = tangential_block(e, face, t.label)?;
            let dofs = system.dofs(face.tet)?;
            let coefficient = impedance.coefficient(omega).im;
            for (drive, losses) in drives.iter().zip(&mut out) {
                let (Some((beta_nu, field)), Some(losses)) = (drive, losses) else { continue };
                let x: Vec<Complex64> = dofs.iter().map(|d| field.get(*d).copied().unwrap_or_default()).collect();
                let share = coefficient / beta_nu * squared(&block, &x);
                if !share.is_finite() {
                    return Err(Error::Singular(format!("element {}: the power into its face is not finite", t.label)));
                }
                if metal {
                    losses.faces.push(share);
                } else {
                    losses.radiated += share;
                }
            }
        }
        Ok(out)
    }
}

/// ∮ |E_t|² dS = xᴴ B x of a face's real symmetric block B, row by row; B is positive
/// semidefinite, so rounding below zero is none.
fn squared(block: &[f64], x: &[Complex64]) -> f64 {
    let sum: f64 =
        block.chunks(x.len().max(1)).zip(x).map(|(row, xi)| row.iter().zip(x).map(|(b, xj)| b * (xi.re * xj.re + xi.im * xj.im)).sum::<f64>()).sum();
    // A NaN stays one, for the caller to refuse.
    if sum < 0.0 { 0.0 } else { sum }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_square_of_a_complex_vector_is_that_of_its_parts() {
        // B = [[2, 1], [1, 3]], x = (1 + 2j, −1j): 2·5 + 3·1 + 2 Re(conj(x₀) x₁) = 13 + 2·(−2).
        let x = [Complex64::new(1.0, 2.0), Complex64::new(0.0, -1.0)];
        assert_eq!(squared(&[2.0, 1.0, 1.0, 3.0], &x), 9.0);
        assert!(squared(&[f64::NAN], &x[..1]).is_nan());
    }
}
