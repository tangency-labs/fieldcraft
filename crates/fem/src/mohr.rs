//! Mohr–Coulomb's perfect plasticity of soil and rock, and Tresca's, which is Mohr–Coulomb's without friction.
//!
//! With the principal stresses σ₁ ≥ σ₂ ≥ σ₃ (tension positive), the cohesion c and the friction angle φ, the
//! shear stress on no plane passes c − σₙ tan φ:
//!
//! (1 + sin φ) σ₁ − (1 − sin φ) σ₃ ≤ 2c cos φ,
//!
//! a pyramid of six planes about the pressure axis, whose apex is an even tension of c cot φ. Flow is along
//! the same function of the dilation angle ψ.
//!
//! **Return** (E. A. de Souza Neto, D. Perić, D. R. J. Owen, *Computational Methods for Plasticity*, Wiley 2008,
//! §8.2; J. Clausen, L. Damkilde, L. Andersen, *An efficient return algorithm for non-associated plasticity with
//! linear yield criteria in principal stress space*, Comput. Struct. 85:1795–1807, 2007). In the principal frame of the
//! trial strain, which the return keeps, everything is linear, so it is exact in one step. With n the planes'
//! normals, m the flow's and D the elastic stiffness of the principal values,
//!
//! σ = σ* − D m (nᵀ D m)⁻¹ (nᵀ σ* − 2c cos φ),
//!
//! 1. to the plane of σ₁ and σ₃, if the stresses keep their order;
//! 2. else to an edge, with two planes: where σ₂ = σ₃ (as in triaxial compression) if
//!    (1 − sin ψ) σ₁* − 2σ₂* + (1 + sin ψ) σ₃* > 0, or where σ₁ = σ₂ (triaxial extension);
//! 3. else, if that is past the apex, to the apex.
//!
//! The tangent between the principal values is D − D m (nᵀ D m)⁻¹ nᵀ D, nothing at the apex. The shear between two
//! principal directions keeps (σ_A − σ_B)/(ε_A* − ε_B*) of its strain (de Souza Neto et al. 2008, app. A).

use crate::Result;
use crate::constitutive::{PAIRS, Tangent, push_forward, sandwich};
use crate::rotation::{Mat3, voigt};

/// The share of the elastic stiffness that a plastic point's tangent keeps on top of its own. On an edge and at
/// the apex the point resists almost nothing, and a mesh of such points has no solution to factorize. It changes
/// the way to a converged solution, never the solution: the error of an iteration falls by about this factor.
pub(crate) const FLOOR: f64 = 1e-3; // unit-factors: a share of the stiffness

/// How far past the surface, as a share of the strength, a trial stress is still on it.
const ON_SURFACE: f64 = 1e-13;

/// Mohr–Coulomb's pyramid.
#[derive(Debug, Clone, PartialEq)]
pub struct MohrCoulomb {
    /// sin φ.
    friction: f64,
    /// sin ψ.
    dilation: f64,
    /// 2c cos φ.
    strength: f64,
}

/// A return, by the trial strain's principal directions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct MohrReturn {
    pub stress: [f64; 3],
    /// Between the principal values.
    pub tangent: Mat3,
    /// τ_AB over ε_AB between the directions of each pair xy, xz and yz.
    pub shear: [f64; 3],
    /// The plastic strain's increment; none where the trial was elastic.
    pub flow: Option<[f64; 3]>,
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The normal of the plane on which `most` is the largest principal stress and `least` the smallest.
fn normal(most: usize, least: usize, sine: f64) -> [f64; 3] {
    let mut n = [0.0; 3];
    n[most] = 1.0 + sine;
    n[least] = sine - 1.0;
    n
}

impl MohrCoulomb {
    /// From the cohesion and the angles of friction and dilation in degrees.
    pub fn new(cohesion: f64, friction_angle: f64, dilation_angle: f64) -> MohrCoulomb {
        let phi = friction_angle.to_radians();
        MohrCoulomb { friction: libm::sin(phi), dilation: libm::sin(dilation_angle.to_radians()), strength: 2.0 * cohesion * libm::cos(phi) }
    }

    pub(crate) fn strength(&self) -> f64 {
        self.strength
    }

    /// The return from the principal values `strain` of the trial elastic strain, in any order.
    pub(crate) fn update(&self, shear: f64, bulk: f64, strain: &[f64; 3]) -> MohrReturn {
        let lame = bulk - 2.0 / 3.0 * shear;
        let stiff = |e: &[f64; 3]| {
            let volume = lame * (e[0] + e[1] + e[2]);
            e.map(|e| volume + 2.0 * shear * e)
        };
        let elastic: Mat3 = std::array::from_fn(|i| std::array::from_fn(|j| lame + if i == j { 2.0 * shear } else { 0.0 }));
        let mut order = [0, 1, 2];
        order.sort_by(|a, b| strain[*b].total_cmp(&strain[*a]));
        let trial = stiff(&order.map(|k| strain[k]));
        if !(dot(&normal(0, 2, self.friction), &trial) - self.strength > ON_SURFACE * self.strength) {
            return MohrReturn { stress: stiff(strain), tangent: elastic, shear: [2.0 * shear; 3], flow: None };
        }
        // Onto one plane, or two at once.
        let onto = |planes: [(usize, usize); 2], two: bool| -> ([f64; 3], Mat3) {
            let n = planes.map(|(i, j)| normal(i, j, self.friction));
            let nd = n.map(|n| stiff(&n));
            let dm = planes.map(|(i, j)| stiff(&normal(i, j, self.dilation)));
            let a: [[f64; 2]; 2] = std::array::from_fn(|i| std::array::from_fn(|j| dot(&n[i], &dm[j])));
            let inverse = if two {
                let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
                [[a[1][1] / det, -a[0][1] / det], [-a[1][0] / det, a[0][0] / det]]
            } else {
                [[1.0 / a[0][0], 0.0], [0.0; 2]]
            };
            let over = n.map(|n| dot(&n, &trial) - self.strength);
            let step = inverse.map(|row| row[0] * over[0] + row[1] * over[1]);
            let stress = std::array::from_fn(|i| trial[i] - dm[0][i] * step[0] - dm[1][i] * step[1]);
            let tangent = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let taken = (0..2).map(|p| dm[p][i] * (inverse[p][0] * nd[0][j] + inverse[p][1] * nd[1][j])).sum::<f64>();
                    elastic[i][j] - taken
                })
            });
            (stress, tangent)
        };
        let (mut s, mut t) = onto([(0, 2); 2], false);
        if !(s[0] >= s[1] && s[1] >= s[2]) {
            let compression = (1.0 - self.dilation) * trial[0] - 2.0 * trial[1] + (1.0 + self.dilation) * trial[2] > 0.0;
            (s, t) = onto([(0, 2), if compression { (0, 1) } else { (1, 2) }], true);
            if s[0] < s[2] && self.friction > 0.0 {
                (s, t) = ([0.5 * self.strength / self.friction; 3], [[0.0; 3]; 3]);
            } else {
                // The edge's two stresses are the same but for round-off, which over a small difference of their strains
                // would be a stiffness of its own.
                let (a, b) = if compression { (1, 2) } else { (0, 1) };
                let both = 0.5 * (s[a] + s[b]);
                (s[a], s[b]) = (both, both);
            }
        }
        // Back to the order given.
        let mut stress = [0.0; 3];
        let mut tangent = [[0.0; 3]; 3];
        for i in 0..3 {
            stress[order[i]] = s[i];
            for j in 0..3 {
                tangent[order[i]][order[j]] = t[i][j];
            }
        }
        let mean = (stress[0] + stress[1] + stress[2]) / 3.0;
        let kept = |k: usize| (stress[k] - mean) / (2.0 * shear) + mean / (3.0 * bulk);
        let largest = strain.iter().fold(0.0f64, |m, e| m.max(e.abs()));
        let shares = std::array::from_fn(|p| {
            let (a, b) = PAIRS[p + 3];
            let apart = strain[a] - strain[b];
            // Equal strains return to an edge or the apex, where the stresses stay equal.
            if apart.abs() <= f64::EPSILON * largest { 0.0 } else { (stress[a] - stress[b]) / apart }
        });
        MohrReturn { stress, tangent, shear: shares, flow: Some(std::array::from_fn(|k| strain[k] - kept(k))) }
    }

    /// The return of the principal values `strain` along the columns of `q`: the stress (tensor components), the
    /// tangent for the solver in the global axes, and the principal values of the plastic strain's increment. The
    /// solver's factorization is symmetric, so without associated flow it gets the symmetric part, as for
    /// Drucker–Prager's cone; a plastic point keeps [`FLOOR`] of its elastic stiffness.
    pub(crate) fn respond(&self, shear: f64, bulk: f64, strain: &[f64; 3], q: &Mat3) -> Result<([f64; 6], Tangent, Option<[f64; 3]>)> {
        let r = self.update(shear, bulk, strain);
        if !r.stress.iter().all(|s| s.is_finite()) {
            return Err(crate::Error::Degenerate("the Mohr–Coulomb material point has no return: its strain is out of range".into()));
        }
        // The returned stress must not lie past the Coulomb surface. Near φ = 90° the edge's two planes nearly
        // coincide and their solve loses digits; an overshoot beyond the square root of the machine's precision
        // is an inaccurate return, an error rather than a stress.
        let mut order = [0, 1, 2];
        order.sort_by(|a, b| strain[*b].total_cmp(&strain[*a]));
        let sorted = order.map(|k| r.stress[k]);
        // The round-off of the terms subtracted is what the tolerance allows for, as large as they are, and as
        // large as the stresses they come from (a small strength is no measure of it).
        let terms = dot(&normal(0, 2, self.friction), &sorted);
        let stress = sorted.iter().fold(0.0f64, |a, s| a.max(s.abs()));
        if terms - self.strength > f64::EPSILON.sqrt() * (terms.abs() + self.strength.abs() + stress) {
            return Err(crate::Error::Degenerate(
                "the Mohr–Coulomb return overshoots its yield surface: the friction or dilation angle is too close to 90°".into(),
            ));
        }
        let floor = if r.flow.is_some() { FLOOR } else { 0.0 };
        let mut d = [[0.0; 6]; 6];
        for i in 0..3 {
            for j in 0..3 {
                let elastic = bulk - 2.0 / 3.0 * shear + if i == j { 2.0 * shear } else { 0.0 };
                d[i][j] = 0.5 * (r.tangent[i][j] + r.tangent[j][i]) + floor * elastic;
            }
            // Engineering shears.
            d[i + 3][i + 3] = 0.5 * r.shear[i] + floor * shear;
        }
        let stress = std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|a| r.stress[a] * q[i][a] * q[j][a]).sum()));
        Ok((voigt(&stress), sandwich(&push_forward(q), &d), r.flow))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const G: f64 = 8000.0;
    const K: f64 = 16_000.0;
    const C: f64 = 10.0;

    /// The largest of the six planes' excess over the strength.
    fn excess(m: &MohrCoulomb, s: &[f64; 3]) -> f64 {
        let planes = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)];
        planes.into_iter().map(|(i, j)| dot(&normal(i, j, m.friction), s) - m.strength).fold(f64::NEG_INFINITY, f64::max)
    }

    /// Trial strains that return to a plane, to both kinds of edge and to the apex: the stress is on the surface,
    /// its tangent is that of the stress, and with associated flow no stress inside the surface does more work on
    /// the plastic strain (R. Hill's principle of maximum plastic work).
    #[test]
    fn every_part_of_the_pyramid_is_returned_to() {
        // Principal strains, in thousandths, and how many principal stresses are equal after (without friction
        // there is no apex).
        let cases = [
            ([2.0, 0.1, -2.5], 1, "a plane"),
            ([-2.5, 2.0, 0.1], 1, "a plane, in another order"),
            ([2.5, 2.499, -4.0], 2, "the edge of extension"),
            ([3.0, -1.4, -1.5], 2, "the edge of compression"),
            ([2.0, 1.9, 1.7], 3, "the apex"),
        ];
        for (phi, psi) in [(30.0, 30.0), (30.0, 10.0), (30.0, 0.0), (20.0, 20.0), (0.0, 0.0)] {
            let m = MohrCoulomb::new(C, phi, psi);
            for (strain, equal, what) in cases {
                let e = strain.map(|x| 1e-3 * x);
                let r = m.update(G, K, &e);
                if phi == 0.0 && equal == 3 {
                    assert!(r.flow.is_none(), "an even tension does not yield without friction");
                    continue;
                }
                let flow = r.flow.unwrap();
                let what = format!("{what}, φ = {phi}, ψ = {psi}: {r:?}");
                assert!(excess(&m, &r.stress).abs() < 1e-10 * C, "{what}");
                let same = |a: usize, b: usize| usize::from((r.stress[a] - r.stress[b]).abs() < 1e-9 * C);
                assert_eq!(same(0, 1) + same(0, 2) + same(1, 2), [0, 0, 1, 3][equal], "{what}");
                let h = 1e-9;
                for j in 0..3 {
                    let at = |h: f64| {
                        let mut e = e;
                        e[j] += h;
                        m.update(G, K, &e).stress
                    };
                    let (up, down) = (at(h), at(-h));
                    for i in 0..3 {
                        let slope = (up[i] - down[i]) / (2.0 * h);
                        assert!((slope - r.tangent[i][j]).abs() < 1e-5 * G, "{what}: {i} {j} {slope}");
                    }
                }
                if phi == psi {
                    for inside in [[0.0; 3], [5.0, 0.0, 0.0], [0.0, -15.0, 0.0], [-4.0, -8.0, -10.0], [3.0, -8.0, -8.0]] {
                        assert!(excess(&m, &inside) < 0.0);
                        assert!((0..3).map(|k| (r.stress[k] - inside[k]) * flow[k]).sum::<f64>() > 0.0, "{what}");
                    }
                }
                // The volume grows by sin ψ of the shear, except at the apex.
                if equal < 3 {
                    let volume: f64 = flow.iter().sum();
                    let sheared: f64 = flow.iter().map(|f| f.abs()).sum();
                    assert!((volume - m.dilation * sheared).abs() < 1e-12, "{what}");
                }
            }
        }
    }

    /// On an edge the shear between the two equal stresses has no stiffness, however little their strains differ.
    #[test]
    fn an_edge_has_no_shear_stiffness_of_round_off() {
        let m = MohrCoulomb::new(C, 30.0, 30.0);
        for k in 0..200 {
            let apart = 1e-17 * f64::from(k);
            let pressed = m.update(G, K, &[-0.0055, 0.0021 + apart, 0.0021 - apart]);
            let pulled = m.update(G, K, &[0.0055, -0.002 + apart, -0.002 - apart]);
            for r in [pressed, pulled] {
                assert!(r.flow.is_some() && r.stress[1] == r.stress[2] && r.shear[2] == 0.0, "{r:?}");
            }
        }
    }

    #[test]
    fn strains_inside_the_pyramid_are_elastic_and_wild_ones_are_errors() {
        let m = MohrCoulomb::new(C, 30.0, 30.0);
        let r = m.update(G, K, &[1e-4, 0.0, -1e-4]);
        assert!(r.flow.is_none() && (r.stress[0] - 1.6).abs() < 1e-12 && r.stress[1].abs() < 1e-12, "{r:?}");
        let q = crate::rotation::IDENTITY;
        for wild in [[f64::NAN, 0.0, 0.0], [f64::INFINITY, 0.0, 0.0], [1e305, -1e305, 0.0]] {
            assert!(m.respond(G, K, &wild, &q).is_err(), "{wild:?}");
        }
    }
}
