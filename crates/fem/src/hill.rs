//! Hill's yield of a rolled or extruded metal, whose strength differs by direction (R. Hill, *A theory
//! of the yielding and plastic flow of anisotropic metals*, Proc. R. Soc. Lond. A 193:281–297, 1948).
//!
//! In the material's axes 1 (rolling), 2 (transverse) and 3 (normal to the sheet) the equivalent stress is
//!
//! q² = F (σ₂₂ − σ₃₃)² + G (σ₃₃ − σ₁₁)² + H (σ₁₁ − σ₂₂)² + 2L σ₂₃² + 2M σ₁₃² + 2N σ₁₂² = σ·Pσ,
//!
//! with q ≤ Y(ε̄), the yield stress along the direction that the constants are relative to, and flow along
//! Pσ, so that q dε̄ is the plastic work. It does not see the pressure and keeps the volume.
//!
//! **Return** (J. C. Simo, T. J. R. Hughes, *Computational Inelasticity*, Springer 1998, §3.4, with P in place of
//! the plane stress projection; R. de Borst, P. H. Feenstra, *Studies in anisotropic plasticity with reference to
//! the Hill criterion*, Int. J. Numer. Methods Eng. 29:315–336, 1990): fully implicit, from the trial elastic
//! strain e*,
//!
//! σ = Ξ e*, Ξ = (C⁻¹ + λP)⁻¹, Δε_p = λPσ, Δε̄ = λq.
//!
//! q falls and λq rises as λ grows, so with a hardening that never falls q(λ) = Y(ε̄ + λq) has one root, found
//! by Newton's method inside a bracket. The consistent tangent is
//!
//! Ξ − (1 − λY′) v vᵀ/(a + Y′(q² − λa)), v = ΞPσ, a = σ·Pv,
//!
//! which is symmetric. The denominator is above 0 since λa ≤ q².

use fieldcraft_model::HardeningPoint;

use crate::constitutive::{Tangent, push_forward, sandwich};
use crate::dense::inverse3;
use crate::rotation::{Mat3, rotate, rotate_strain, transpose};
use crate::{Error, Result};

/// Most doublings of the bracket, and most iterations inside it.
const MAX_ITERATIONS: usize = 200;
/// How closely, as a share, the stress returns to the yield surface.
const ON_SURFACE: f64 = 1e-13;

/// Hill's surface and its hardening.
#[derive(Debug, Clone, PartialEq)]
pub struct Hill {
    /// F, G and H.
    normal: [f64; 3],
    /// 2N, 2M and 2L: of σ₁₂, σ₁₃ and σ₂₃.
    shear: [f64; 3],
    /// The material's axes, as rows.
    axes: Mat3,
    /// (Plastic strain, yield stress), constant after the last.
    points: Vec<(f64, f64)>,
}

/// What a return did.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct HillReturn {
    /// Tensor components.
    pub stress: [f64; 6],
    pub tangent: Tangent,
    /// The increments of the plastic strain (engineering shears) and of the equivalent one; none where
    /// the trial was elastic.
    pub flow: Option<([f64; 6], f64)>,
}

fn dot(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

impl Hill {
    /// From the yield stresses along 11, 22, 33, 12, 13 and 23 as shares of the reference one (the shear
    /// ones of it over √3), the axes 1, 2 and 3 as rows and the hardening.
    pub fn new(ratios: &[f64; 6], axes: Mat3, points: &[HardeningPoint]) -> Hill {
        let of = |r: f64| 1.0 / (r * r);
        let [a, b, c, s12, s13, s23] = ratios.map(of);
        Hill {
            normal: [0.5 * (b + c - a), 0.5 * (a + c - b), 0.5 * (a + b - c)],
            shear: [3.0 * s12, 3.0 * s13, 3.0 * s23],
            axes,
            points: points.iter().map(|p| (p.strain, p.stress)).collect(),
        }
    }

    pub(crate) fn points(&self) -> &[(f64, f64)] {
        &self.points
    }

    /// The part of P between the direct stresses.
    fn block(&self) -> Mat3 {
        let [f, g, h] = self.normal;
        [[g + h, -h, -g], [-h, f + h, -f], [-g, -f, f + g]]
    }

    /// Pσ, a strain with engineering shears, in the material's axes.
    fn flow(&self, s: &[f64; 6]) -> [f64; 6] {
        let p = self.block();
        std::array::from_fn(|k| if k < 3 { (0..3).map(|j| p[k][j] * s[j]).sum() } else { self.shear[k - 3] * s[k] })
    }

    /// The stress from the trial elastic strain `strain` (engineering shears, global axes) and the
    /// equivalent plastic strain `before`.
    pub(crate) fn update(&self, shear: f64, bulk: f64, strain: &[f64; 6], before: f64) -> Result<HillReturn> {
        let e = rotate_strain(&self.axes, strain);
        let p = self.block();
        // The isotropic compliance between the direct stresses.
        let (own, other) = (1.0 / (9.0 * bulk) + 1.0 / (3.0 * shear), 1.0 / (9.0 * bulk) - 1.0 / (6.0 * shear));
        let lost = || Error::Degenerate("the anisotropic plastic material point has no return: its strain is out of range".into());
        // Ξ at λ: the block of the direct stresses, and the shears' diagonal.
        let softened = |l: f64| -> Result<(Mat3, [f64; 3])> {
            let m: Mat3 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { own } else { other } + l * p[i][j]));
            Ok((inverse3(&m).ok_or_else(lost)?.0, self.shear.map(|s| 1.0 / (1.0 / shear + l * s))))
        };
        let apply = |(m, d): &(Mat3, [f64; 3]), v: &[f64; 6]| -> [f64; 6] {
            std::array::from_fn(|k| if k < 3 { (0..3).map(|j| m[k][j] * v[j]).sum() } else { d[k - 3] * v[k] })
        };
        let hardening = |e: f64| crate::plasticity::table(&self.points, e);
        // The stress, its flow and q at λ.
        let at = |l: f64| -> Result<((Mat3, [f64; 3]), [f64; 6], [f64; 6], f64)> {
            let xi = softened(l)?;
            let s = apply(&xi, &e);
            let flow = self.flow(&s);
            // Checked before the clamp at zero, which would turn a NaN into zero.
            let squared = dot(&s, &flow);
            if !squared.is_finite() || !s.iter().all(|c| c.is_finite()) {
                return Err(lost());
            }
            let q = squared.max(0.0).sqrt();
            Ok((xi, s, flow, q))
        };
        let (mut xi, mut s, mut flow, mut q) = at(0.0)?;
        let mut tangent = [[0.0; 6]; 6];
        let mut l = 0.0;
        let plastic = q > hardening(before).0;
        if plastic {
            let (mut low, mut high) = (0.0, 1.0 / (3.0 * shear));
            let mut tries = 0;
            while {
                let q = at(high)?.3;
                q > hardening(before + high * q).0
            } {
                (low, high) = (high, 2.0 * high);
                tries += 1;
                if tries == MAX_ITERATIONS {
                    return Err(lost());
                }
            }
            for _ in 0..MAX_ITERATIONS {
                let (yields, slope) = hardening(before + l * q);
                let over = q - yields;
                if over.abs() <= ON_SURFACE * yields || high - low <= f64::EPSILON * high {
                    break;
                }
                if over > 0.0 {
                    low = l
                } else {
                    high = l
                }
                let v = apply(&xi, &flow);
                let fall = -dot(&flow, &v) / q;
                let next = l - over / (fall - slope * (q + l * fall));
                l = if next > low && next < high { next } else { 0.5 * (low + high) };
                (xi, s, flow, q) = at(l)?;
            }
            // Out of iterations, or the bracket closed before the stress reached the surface: an
            // inaccurate return (near-incompressible compliance) is an error, not a stress. A root found by
            // iteration is accurate to about the square root of the machine's precision.
            let (yields, _) = hardening(before + l * q);
            if (q - yields).abs() > f64::EPSILON.sqrt() * yields {
                return Err(Error::Degenerate(
                    "the anisotropic return did not reach the yield surface: the material is too close to incompressible for it".into(),
                ));
            }
        }
        for i in 0..3 {
            for j in 0..3 {
                tangent[i][j] = xi.0[i][j];
            }
            tangent[i + 3][i + 3] = xi.1[i];
        }
        if plastic {
            let (_, slope) = hardening(before + l * q);
            let v = apply(&xi, &flow);
            let a = dot(&flow, &v);
            let share = (1.0 - l * slope) / (a + slope * (q * q - l * a));
            for i in 0..6 {
                for j in 0..6 {
                    tangent[i][j] -= share * v[i] * v[j];
                }
            }
        }
        // Back to the global axes.
        let back = transpose(&self.axes);
        Ok(HillReturn {
            stress: rotate(&back, &s),
            tangent: sandwich(&push_forward(&back), &tangent),
            flow: plastic.then(|| (rotate_strain(&back, &flow.map(|f| l * f)), l * q)),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rotation::IDENTITY;
    use fieldcraft_model::lankford_ratios;

    /// Pulled at 0°, 45° and 90° to the rolling direction a sheet thins as its r-values say, width
    /// strain over thickness strain, and yields at Hill's stress.
    #[test]
    fn a_sheet_has_its_r_values() {
        let r = [1.8, 1.4, 2.3];
        let ratios = lankford_ratios(&r);
        let h = Hill::new(&ratios, IDENTITY, &[HardeningPoint { strain: 0.0, stress: 200.0 }]);
        for (angle, r) in [0.0f64, 45.0, 90.0].into_iter().zip(r) {
            let (s, c) = angle.to_radians().sin_cos();
            let pull = [c * c, s * s, 0.0, c * s, 0.0, 0.0];
            let e = h.flow(&pull);
            let width = e[0] * s * s + e[1] * c * c - e[3] * c * s;
            assert!((width / e[2] - r).abs() < 1e-12, "{angle}: {} vs {r}", width / e[2]);
            assert!((e[0] + e[1] + e[2]).abs() < 1e-14);
            let q = dot(&pull, &e).sqrt();
            let want = [1.0, 1.0 / q, ratios[1]][(angle / 45.0) as usize];
            assert!((1.0 / q - want).abs() < 1e-12, "{angle}");
        }
        assert_eq!(lankford_ratios(&[1.0; 3]).map(|x| (x * 1e12).round()), [1e12; 6]);
    }
}
