//! The perfectly matched layer of open electromagnetic problems (RFC 0001, phase 4): the
//! complex coordinate stretch and the anisotropic medium it makes, for slabs on a box's faces.
//!
//! **Stretch.** Across a layer of thickness d, at the depth fraction ξ ∈ [0, 1] from its inner
//! face, the coordinate normal to it is stretched by s(ξ) = 1 − j σ(ξ)/k₀ with the profile
//! σ(ξ) = σ₀ ξ² (W. C. Chew, W. H. Weedon, *A 3D perfectly matched medium from modified Maxwell's
//! equations with stretched coordinates*, Microwave Opt. Technol. Lett. 7(13):599–604, 1994; the
//! polynomial grading from J.-M. Jin, *The Finite Element Method in Electromagnetics*, 3rd ed.,
//! Wiley 2014, §9.6). A wave e^{−jk₀x} entering at normal incidence is damped by
//! e^{−∫σ dx} = e^{−σ₀ d/3} on the way in and as much on the way back, so the layer backed by a
//! perfect conductor reflects R = e^{−2σ₀ d/3} before discretisation: σ₀ = 3 ln(1/R) / (2d)
//! ([`Profile::new`]). The stretch divided by k₀ makes the attenuation the same at every
//! frequency.
//!
//! **Box.** With stretches s_x, s_y, s_z (1 outside the slabs along that axis), the layer is the
//! uniaxial medium εᵣΛ, μᵣΛ with Λ = diag(s_y s_z / s_x, s_z s_x / s_y, s_x s_y / s_z)
//! (Z. S. Sacks, D. M. Kingsland, R. Lee, J.-F. Lee, *A perfectly matched anisotropic absorber
//! for use as an absorbing boundary condition*, IEEE Trans. Antennas Propag. 43(12):1460–1463,
//! 1995) ([`box_tensor`]): diagonal in the global axes. The stretch grows with the depth inside
//! an element, so its element matrices are integrated point by point
//! ([`crate::nedelec::EdgeTet::weighted`]).
//!
//! Adapted from EMCraft's `crates/solver/src/driven/pml.rs` (MIT OR Apache-2.0, by this
//! module's author).

use num_complex::Complex64;

use crate::{Error, Result};

/// A symmetric 3 × 3 complex tensor, row-major.
pub type Tensor = [[Complex64; 3]; 3];

/// The identity tensor.
pub const IDENTITY: Tensor = {
    let (o, z) = (Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0));
    [[o, z, z], [z, o, z], [z, z, o]]
};

/// A layer's grading: its thickness and the strength σ₀ of its profile σ₀ ξ².
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Profile {
    thickness: f64,
    sigma0: f64,
}

impl Profile {
    /// The profile of a layer `thickness` thick (m) designed to reflect `reflection` at normal
    /// incidence before discretisation: σ₀ = 3 ln(1/R) / (2d). Refused unless the thickness is
    /// finite and above zero and 0 < R < 1.
    pub fn new(thickness: f64, reflection: f64) -> Result<Profile> {
        if !(thickness.is_finite() && thickness > 0.0) {
            return Err(Error::Invalid(format!("a perfectly matched layer's thickness is finite and above zero, got {thickness}")));
        }
        if !(reflection > 0.0 && reflection < 1.0) {
            return Err(Error::Invalid(format!("a perfectly matched layer's design reflection lies between 0 and 1, got {reflection}")));
        }
        // −1.5 ln R / d: neither 1/R nor 2d is formed, so neither overflows on its own.
        let sigma0 = -1.5 * libm::log(reflection) / thickness;
        if !(sigma0.is_finite() && sigma0 > 0.0) {
            return Err(Error::Invalid(format!("a perfectly matched layer {thickness} m thick cannot reflect as little as {reflection}")));
        }
        Ok(Profile { thickness, sigma0 })
    }

    /// The thickness, m.
    pub fn thickness(&self) -> f64 {
        self.thickness
    }

    /// σ₀, 1/m.
    pub fn sigma0(&self) -> f64 {
        self.sigma0
    }

    /// s(ξ) = 1 − j(σ₀/k₀)ξ² at the depth fraction ξ (clamped to [0, 1]: no stretch before the
    /// layer, its last value beyond it). Refused when the stretch is not finite (a k₀ so small
    /// that σ₀ξ²/k₀ overflows).
    pub fn stretch(&self, xi: f64, k0: f64) -> Result<Complex64> {
        let k0 = wavenumber(k0)?;
        let xi = xi.clamp(0.0, 1.0);
        // The depth first: at the inner face no stretch, whatever σ₀/k₀ would be.
        let g = self.sigma0 * xi * xi / k0;
        if !g.is_finite() {
            return Err(Error::Invalid(format!("a perfectly matched layer's stretch at depth {xi} is not finite at k₀ = {k0}")));
        }
        Ok(Complex64::new(1.0, -g))
    }
}

/// k₀, checked: the stretch divides by it.
fn wavenumber(k0: f64) -> Result<f64> {
    if k0.is_finite() && k0 > 0.0 {
        Ok(k0)
    } else {
        Err(Error::Invalid(format!("a perfectly matched layer needs a wavenumber above zero, got {k0}")))
    }
}

/// The diagonal of Λ for the slabs on a box's faces, from the stretches s_x, s_y, s_z at a
/// point (1 outside the slabs along that axis; each slab may have its own [`Profile`]).
/// Each entry divides before it multiplies, s_y (s_z / s_x), and divides by Smith's scaled rule
/// ([`quotient`]), so stretches whose products overflow still give their finite tensor.
pub fn box_tensor([sx, sy, sz]: [Complex64; 3]) -> [Complex64; 3] {
    [sy * quotient(sz, sx), sz * quotient(sx, sy), sx * quotient(sy, sz)]
}

/// a / b without forming |b|², which overflows for parts of b near 1e155 (R. L. Smith,
/// *Algorithm 116: Complex division*, Commun. ACM 5(8):435, 1962): for Λ and for its
/// reciprocal ν Λ⁻¹.
pub fn quotient(a: Complex64, b: Complex64) -> Complex64 {
    if b.re.abs() >= b.im.abs() {
        let r = b.im / b.re;
        let d = b.re + b.im * r;
        Complex64::new((a.re + a.im * r) / d, (a.im - a.re * r) / d)
    } else {
        let r = b.re / b.im;
        let d = b.re * r + b.im;
        Complex64::new((a.re * r + a.im) / d, (a.im * r - a.re) / d)
    }
}

/// diag(v) as a tensor.
pub fn diagonal(v: [Complex64; 3]) -> Tensor {
    let z = Complex64::new(0.0, 0.0);
    [[v[0], z, z], [z, v[1], z], [z, z, v[2]]]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: Complex64, b: Complex64) -> bool {
        (a - b).norm() <= 1e-15 * b.norm().max(1.0)
    }

    #[test]
    fn the_profile_reflects_what_it_is_designed_for() {
        // e^{−2σ₀d/3} = R, to rounding.
        for (d, r) in [(0.008, 1e-6), (1.0, 1e-3), (0.25, 0.5)] {
            let p = Profile::new(d, r).unwrap();
            assert!(((-2.0 * p.sigma0() * d / 3.0).exp() / r - 1.0).abs() < 1e-14, "{d} {r}");
        }
        for (d, r) in [(0.0, 1e-6), (-1.0, 1e-6), (f64::NAN, 1e-6), (f64::INFINITY, 1e-6), (1.0, 0.0), (1.0, 1.0), (1.0, f64::NAN), (5e-324, 1e-300)]
        {
            assert!(Profile::new(d, r).is_err(), "{d} {r}");
        }
        // At the ends of the range: R = 1e-310 is subnormal (its reciprocal overflows, its
        // logarithm does not), and a layer 1e308 m thick has a tiny σ₀ but not none.
        assert!((Profile::new(1.0, 1e-310).unwrap().sigma0() / (1.5 * 310.0 * std::f64::consts::LN_10) - 1.0).abs() < 1e-14);
        assert!(Profile::new(1e308, 0.5).unwrap().sigma0() > 0.0);
    }

    #[test]
    fn the_stretch_grows_with_the_square_of_the_depth() {
        let p = Profile::new(0.5, 1e-6).unwrap();
        let k0 = 2.0;
        assert_eq!(p.stretch(0.0, k0).unwrap(), Complex64::new(1.0, 0.0));
        assert!(close(p.stretch(0.5, k0).unwrap(), Complex64::new(1.0, -p.sigma0() / k0 * 0.25)));
        // Clamped: before the layer none, beyond it its last value.
        assert_eq!(p.stretch(-1.0, k0).unwrap(), Complex64::new(1.0, 0.0));
        assert_eq!(p.stretch(3.0, k0).unwrap(), p.stretch(1.0, k0).unwrap());
        for k0 in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(p.stretch(0.5, k0).is_err(), "{k0}");
        }
        // A tiny k₀: no stretch at the inner face, and a deeper one that overflows refused.
        assert_eq!(p.stretch(0.0, 1e-310).unwrap(), Complex64::new(1.0, 0.0));
        assert!(p.stretch(0.5, 1e-310).is_err());
    }

    #[test]
    fn a_box_slab_is_the_uniaxial_medium_of_its_normal() {
        let p = Profile::new(0.5, 1e-6).unwrap();
        let k0 = 3.0;
        // Outside every slab: vacuum.
        let one = Complex64::new(1.0, 0.0);
        assert_eq!(box_tensor([one; 3]), [one; 3]);
        // In the slab normal to x only: diag(1/s, s, s).
        let s = p.stretch(0.7, k0).unwrap();
        let l = box_tensor([s, one, one]);
        assert!(close(l[0], 1.0 / s) && close(l[1], s) && close(l[2], s), "{l:?}");
        // In a corner the stretches multiply: Λ_x = s_y s_z / s_x.
        let (sx, sy, sz) = (p.stretch(0.2, k0).unwrap(), p.stretch(0.5, k0).unwrap(), p.stretch(0.9, k0).unwrap());
        let l = box_tensor([sx, sy, sz]);
        assert!(close(l[0], sy * sz / sx) && close(l[1], sz * sx / sy) && close(l[2], sx * sy / sz), "{l:?}");
        // Equal stretches whose products overflow: each entry is the stretch itself.
        let s = Complex64::new(1.0, -1e160);
        let l = box_tensor([s; 3]);
        assert!(l.iter().all(|x| close(*x, s)), "{l:?}");
        // The scaled quotient on both branches, against the plain one where that does not overflow.
        for (a, b) in [(Complex64::new(3.0, -2.0), Complex64::new(1.0, -4.0)), (Complex64::new(-1.0, 5.0), Complex64::new(7.0, 0.5))] {
            assert!(close(quotient(a, b), a / b), "{a} {b}");
        }
        // The reciprocal of a stretch whose |s|² overflows: about j/5.18e155, not zero; and of 1, 1.
        let s = Complex64::new(1.0, -5.18e155);
        let r = quotient(Complex64::new(1.0, 0.0), s);
        assert!((r.im * 5.18e155 - 1.0).abs() < 1e-15 && r.re >= 0.0, "{r}");
        assert_eq!(quotient(Complex64::new(1.0, 0.0), Complex64::new(1.0, 0.0)), Complex64::new(1.0, 0.0));
    }
}
