//! The sources of driven electromagnetic problems as the load vectors of Nédélec edge elements
//! (docs/rfc/0001-electromagnetics.md §3.4, phase 4), for the weak form of
//! curl ν curl E − k₀² ε E = −jωμ₀ J,
//!
//! ∫ curl Nᵢ · ν curl E dV − k₀² ∫ Nᵢ · ε E dV = bᵢ = −jωμ₀ ∫ Nᵢ · J dV
//!
//! (time dependence e^{jωt}; ν = 1/μᵣ and ε = εᵣ diagonal in the global axes, complex for a
//! lossy material; J.-M. Jin, *The Finite Element Method in Electromagnetics*, 3rd ed.,
//! Wiley–IEEE Press 2014).
//!
//! **A Hertzian dipole** of moment I l (A·m) at r₀, J = I l δ(r − r₀): bᵢ = −jωμ₀ Nᵢ(r₀) · I l,
//! from the element that holds r₀. On a face shared by two elements the normal component of the
//! functions jumps, so the caller places the dipole inside one, or picks one.
//!
//! **A plane wave** E_inc = E₀ e^{−jk·r}, k = k₀ k̂, k̂ · E₀ = 0, in the scattered-field
//! formulation (Jin): the unknown is E_s = E − E_inc, and since E_inc solves the free-space
//! equation, curl curl E_inc = k₀² E_inc, the residual it leaves where the material is not
//! vacuum is the load,
//!
//! bᵢ = k₀² ∫ Nᵢ · (ε − 1) E_inc dV − ∫ curl Nᵢ · (ν − 1) curl E_inc dV,   curl E_inc = −j k × E_inc,
//!
//! zero in vacuum. On a perfect conductor E_s × n = −E_inc × n is a Dirichlet value, given where
//! the system is assembled.
//!
//! **Its integral.** About the element's centroid c, e^{−jk·r} = e^{−jk·c} e^{−jθ} with
//! θ = k · (r − c), |θ| ≤ φ = maxᵢ |k · (xᵢ − c)| over the corners (θ is linear). The Taylor
//! polynomial of e^{−jθ} of degree M − 1 is within φ^M/M! of it (Taylor's remainder of a function
//! whose derivatives are all of modulus 1), so the smallest M with φ^M/M! ≤ ε makes the
//! difference rounding. A conical product rule exact to the degree of the functions (p = 1 at
//! order 1, 2 at order 2) plus M − 1 integrates that polynomial times each function exactly; its
//! weights are positive, so its error on the whole integrand is at most 2ε ∫ |Nᵢ| dV
//! (`fieldcraft_fem::quadrature::tet_conical`, n = ⌈(p + M + 2)/2⌉ points per direction). An
//! element so large for the wave that n would pass `MAX_LEGENDRE` (φ of about 12 rad, two
//! wavelengths across) is refused: no basis of degree 2 represents the wave on it anyway.

use std::f64::consts::PI;

use fieldcraft_fem::frame::{Vec3, add, dot, scale, sub, unit};
use fieldcraft_fem::nedelec::{Barycentric, EdgeTet, Order};
use fieldcraft_fem::quadrature::MAX_LEGENDRE;
use num_complex::Complex64;

use crate::cavity::{SPEED_OF_LIGHT, VACUUM_PERMEABILITY};
use crate::radiation::{FREE_SPACE_IMPEDANCE, Phasor, along, cross, diagonal};
use crate::{Error, Result};

/// The vacuum's ν and ε, 1 on every axis.
pub const VACUUM: [Complex64; 3] = [Complex64::new(1.0, 0.0); 3];

/// ω = 2πf, refused unless f is positive and finite.
pub(crate) fn angular(frequency: f64) -> Result<f64> {
    let omega = 2.0 * PI * frequency;
    if frequency > 0.0 && omega.is_finite() {
        Ok(omega)
    } else {
        Err(Error::Invalid(format!("fields and sources need a positive, finite frequency (got {frequency} Hz)")))
    }
}

fn finite(v: &[Complex64]) -> bool {
    v.iter().all(|c| c.is_finite())
}

fn checked(b: Vec<Complex64>) -> Result<Vec<Complex64>> {
    if finite(&b) { Ok(b) } else { Err(Error::Invalid("a source's load overflows: its amplitude is too large".into())) }
}

/// The load of a Hertzian dipole of moment `moment` (I l, A·m, a phasor) at `point` (m) on the
/// element `tet` at `frequency` (Hz), one entry per function of the element. Refuses a point
/// outside the element ([`EdgeTet::holds`]), and numbers that are not finite.
pub fn dipole_load(tet: &EdgeTet, frequency: f64, point: Vec3, moment: Phasor) -> Result<Vec<Complex64>> {
    let omega = angular(frequency)?;
    if !(point.iter().all(|c| c.is_finite()) && finite(&moment)) {
        return Err(Error::Invalid(format!("a dipole at {point:?} has a position or a moment that is not finite")));
    }
    let l = tet.holds(point).ok_or_else(|| Error::Invalid(format!("the dipole at {point:?} is not in this element")))?;
    let c = Complex64::new(0.0, -omega * VACUUM_PERMEABILITY);
    checked(tet.values(l).into_iter().map(|n| c * along(n, &moment)).collect())
}

/// The unit vector along `v`, its parts scaled by the largest before they are squared, so that
/// a direction near the largest or the smallest numbers is the same as [1, 0, 0]'s, as the model
/// takes it; `None` when it is zero or not finite.
fn direction_of(v: Vec3) -> Option<Vec3> {
    let largest = v.iter().fold(0.0f64, |m, c| m.max(c.abs()));
    if !(largest > 0.0 && v.iter().all(|c| c.is_finite())) {
        return None;
    }
    unit(v.map(|c| c / largest))
}

/// A plane wave E₀ e^{−jk·r} in free space.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlaneWave {
    direction: Vec3,
    /// k₀, rad/m.
    wavenumber: f64,
    amplitude: Phasor,
}

impl PlaneWave {
    /// The wave at `frequency` (Hz) travelling along `direction` (made a unit vector) with
    /// amplitude E₀ (V/m, its phase at the origin). Refuses a frequency that is not positive
    /// and finite, a direction with none, numbers that are not finite and an amplitude that is
    /// not transverse: |k̂ · E₀| beyond the rounding of the products,
    /// [`fieldcraft_model::TRANSVERSE_ROUNDING`] Σ |k̂ₐ| |E₀ₐ|.
    pub fn new(frequency: f64, direction: Vec3, amplitude: Phasor) -> Result<PlaneWave> {
        let omega = angular(frequency)?;
        let direction = direction_of(direction).ok_or_else(|| Error::Invalid(format!("a plane wave's direction {direction:?} has no direction")))?;
        if !finite(&amplitude) {
            return Err(Error::Invalid("a plane wave's amplitude is not finite".into()));
        }
        // Both sides on the products k̂ₐ E₀ₐ scaled by their largest part: neither overflows, and
        // a large part across the direction cannot round a small one along it away.
        let products: Phasor = std::array::from_fn(|a| amplitude[a] * direction[a]);
        let largest = products.iter().flat_map(|p| [p.re.abs(), p.im.abs()]).fold(0.0, f64::max);
        let scaled = if largest > 0.0 { products.map(|p| p / largest) } else { products };
        let scale_of: f64 = scaled.iter().map(|p| p.norm()).sum();
        if scaled.iter().sum::<Complex64>().norm() > fieldcraft_model::TRANSVERSE_ROUNDING * scale_of {
            return Err(Error::Invalid(format!("a plane wave's amplitude must be transverse to its direction {direction:?}")));
        }
        Ok(PlaneWave { direction, wavenumber: omega / SPEED_OF_LIGHT, amplitude })
    }

    /// k = k₀ k̂, rad/m.
    pub fn wavevector(&self) -> Vec3 {
        scale(self.direction, self.wavenumber)
    }

    /// E_inc at `point`, V/m.
    pub fn electric(&self, point: Vec3) -> Phasor {
        let (s, c) = libm::sincos(-dot(self.wavevector(), point));
        let phase = Complex64::new(c, s);
        self.amplitude.map(|e| e * phase)
    }

    /// H_inc = k̂ × E_inc / η₀ at `point`, A/m.
    pub fn magnetic(&self, point: Vec3) -> Phasor {
        cross(self.direction, self.electric(point)).map(|h| h / FREE_SPACE_IMPEDANCE)
    }

    /// The scattered-field load of the element `tet` filled with a material of `nu` (1/μᵣ) and
    /// `eps` (εᵣ), diagonal in the global axes (module notes), one entry per function: zero in
    /// vacuum. Refuses an element too large for the wave (module notes), and a material or an
    /// amplitude whose load is not finite.
    pub fn load(&self, tet: &EdgeTet, nu: [Complex64; 3], eps: [Complex64; 3]) -> Result<Vec<Complex64>> {
        let functions = tet.order().functions();
        if nu == VACUUM && eps == VACUUM {
            return Ok(vec![Complex64::new(0.0, 0.0); functions]);
        }
        let k = self.wavevector();
        let one = Complex64::new(1.0, 0.0);
        let (eps, nu) = (eps.map(|e| (e - one) * self.wavenumber * self.wavenumber), nu.map(|n| n - one));
        let mut b = vec![Complex64::new(0.0, 0.0); functions];
        for (l, w) in self.rule(tet)? {
            let e = self.electric(tet.point(l));
            let curl = cross(k, e).map(|c| Complex64::new(0.0, -w) * c);
            let mass = diagonal(eps, e.map(|e| e * w));
            let stiff = diagonal(nu, curl);
            for ((b, n), c) in b.iter_mut().zip(tet.values(l)).zip(tet.curl_values(l)) {
                *b += along(n, &mass) - along(c, &stiff);
            }
        }
        checked(b)
    }

    /// The points and weights (summing to the volume) that integrate the wave over `tet`
    /// (module notes).
    fn rule(&self, tet: &EdgeTet) -> Result<Vec<(Barycentric, f64)>> {
        let corners = tet.corners();
        let centre = scale(corners.iter().fold([0.0; 3], |s, &c| add(s, c)), 0.25);
        let k = self.wavevector();
        let phi = corners.iter().map(|&c| dot(k, sub(c, centre)).abs()).fold(0.0, f64::max);
        let p = match tet.order() {
            Order::One => 1,
            Order::Two => 2,
        };
        // The smallest M with φ^M/M! ≤ ε; past 2 MAX_LEGENDRE the rule is out of reach anyway.
        let (mut m, mut term) = (0, 1.0);
        while term > f64::EPSILON && m <= 2 * MAX_LEGENDRE {
            m += 1;
            term *= phi / m as f64;
        }
        let n = (p + m + 3) / 2;
        if !(phi.is_finite() && n <= MAX_LEGENDRE) {
            return Err(Error::NotSupported(format!(
                "the plane wave turns by {phi} rad across an element from its centroid, more than its integration reaches: refine the mesh"
            )));
        }
        tet.rule(n).map_err(|e| Error::Internal(e.to_string()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_fem::nedelec::{EDGES, Role};

    fn tet(order: Order) -> EdgeTet {
        EdgeTet::new(order, [[0.1, 0.0, 0.2], [1.3, 0.1, -0.1], [0.2, 0.9, 0.3], [0.4, 0.3, 1.1]]).unwrap()
    }

    fn c(re: f64) -> Complex64 {
        Complex64::new(re, 0.0)
    }

    /// The local functions that are Whitney functions, with their edges.
    fn whitney(tet: &EdgeTet) -> Vec<(usize, [usize; 2])> {
        let order = tet.order();
        (0..order.functions())
            .filter_map(|k| match order.role(k) {
                Some(Role::Whitney { edge }) => Some((k, EDGES[edge])),
                _ => None,
            })
            .collect()
    }

    /// Σ over the edges at corner `a` of ± bₑ: the Whitney functions sum to ∇λₐ there,
    /// Σⱼ w_{ja} = ∇λₐ (w_{ij} = λᵢ∇λⱼ − λⱼ∇λᵢ, Σλ = 1).
    fn gradient_sum(tet: &EdgeTet, b: &[Complex64], a: usize) -> Complex64 {
        whitney(tet).iter().filter(|(_, e)| e.contains(&a)).map(|&(k, e)| if e[1] == a { b[k] } else { -b[k] }).sum()
    }

    /// ∫_T e^{−jk·r} dV = 6V Σᵢ e^{αᵢ} / Πⱼ≠ᵢ (αᵢ − αⱼ), αᵢ = −jk·xᵢ: the divided difference of
    /// exp at the corners' phases (the Hermite–Genocchi formula; C. de Boor, "Divided
    /// differences", Surveys in Approximation Theory 1:46–69, 2005), with the sum of its terms'
    /// moduli for its rounding.
    fn phase_integral(tet: &EdgeTet, k: Vec3) -> (Complex64, f64) {
        let alpha = tet.corners().map(|x| Complex64::new(0.0, -dot(k, x)));
        let terms: Vec<Complex64> =
            (0..4).map(|i| alpha[i].exp() / (0..4).filter(|&j| j != i).map(|j| alpha[i] - alpha[j]).product::<Complex64>()).collect();
        let v = 6.0 * tet.volume();
        (terms.iter().sum::<Complex64>() * v, terms.iter().map(|t| t.norm()).sum::<f64>() * v)
    }

    #[test]
    fn a_plane_wave_loads_a_dielectric_as_its_integral_says() {
        // k ≈ 2.5 rad/m against corners about 1 m apart: φ near 1.6, the corners' phases apart
        // by 0.3 rad or more, so the closed form loses under a decade to its divisions.
        let hz = 1.2e8;
        let direction = [0.6, -0.48, 0.64];
        let amplitude = [c(0.8), Complex64::new(1.0, 0.5), c(0.0)];
        let amplitude = [amplitude[0], amplitude[1], (-(amplitude[0] * 0.6) + amplitude[1] * 0.48) / 0.64];
        let wave = PlaneWave::new(hz, direction, amplitude).unwrap();
        let k = wave.wavevector();
        let k0 = 2.0 * PI * hz / SPEED_OF_LIGHT;
        for order in [Order::One, Order::Two] {
            let t = tet(order);
            let (integral, scale_of) = phase_integral(&t, k);
            // ε − 1 = 1: b = k₀² ∫ N · E_inc, and at corner a the sum is k₀² ∇λₐ · E₀ ∫ e^{−jk·r}.
            let b = wave.load(&t, VACUUM, [c(2.0); 3]).unwrap();
            let points = wave.rule(&t).unwrap().len() as f64;
            for a in 0..4 {
                let g = t.grads()[a];
                let want = k0 * k0 * along(g, &amplitude) * integral;
                let size = k0 * k0 * g.iter().zip(&amplitude).map(|(g, e)| g.abs() * e.norm()).sum::<f64>();
                let tol = 16.0 * f64::EPSILON * size * (scale_of + 3.0 * points * t.volume());
                let got = gradient_sum(&t, &b, a);
                assert!((got - want).norm() < tol, "{order:?} {a}: {got} vs {want} ({tol})");
            }
            // ν − 1 = −½: each Whitney function's curl 2∇λᵢ × ∇λⱼ is constant, so
            // bₑ = ½ curl wₑ · (−jk × E₀) ∫ e^{−jk·r}.
            let b = wave.load(&t, [c(0.5); 3], VACUUM).unwrap();
            let kx = cross(k, amplitude).map(|c| Complex64::new(0.0, -1.0) * c);
            for (f, [i, j]) in whitney(&t) {
                let g = t.grads();
                let curl = scale(fieldcraft_fem::frame::cross(g[i], g[j]), 2.0);
                let want = 0.5 * along(curl, &kx) * integral;
                let size = 0.5 * curl.iter().zip(&kx).map(|(c, k)| c.abs() * k.norm()).sum::<f64>();
                let tol = 16.0 * f64::EPSILON * size * (scale_of + 3.0 * points * t.volume());
                assert!((b[f] - want).norm() < tol, "{order:?} curl {f}: {} vs {want}", b[f]);
            }
        }
    }

    #[test]
    fn a_plane_wave_is_a_plane_wave() {
        let wave = PlaneWave::new(SPEED_OF_LIGHT, [0.0, 0.0, 2.0], [c(1.0), c(0.0), c(0.0)]).unwrap();
        let p = [0.3, -0.2, 0.25];
        let (e, h) = (wave.electric(p), wave.magnetic(p));
        // A quarter of its 1 m wavelength along z: E₀ e^{−jπ/2} = −j E₀; H = ẑ × E / η₀ along y.
        assert!((e[0] - Complex64::new(0.0, -1.0)).norm() < 4.0 * f64::EPSILON);
        assert!((h[1] * FREE_SPACE_IMPEDANCE - e[0]).norm() < 8.0 * f64::EPSILON && h[0] == c(0.0) && h[2] == c(0.0));
        assert!(wave.load(&tet(Order::Two), VACUUM, VACUUM).unwrap().iter().all(|b| *b == c(0.0)));
    }

    #[test]
    fn a_dipole_loads_its_element() {
        // At corner a the Whitney loads sum to −jωμ₀ ∇λₐ · I l, wherever the dipole is.
        let hz = 1e9;
        let moment = [Complex64::new(1e-3, 2e-4), c(-5e-4), c(3e-4)];
        let c0 = Complex64::new(0.0, -2.0 * PI * hz * VACUUM_PERMEABILITY);
        for order in [Order::One, Order::Two] {
            let t = tet(order);
            let point = t.point([0.1, 0.2, 0.3, 0.4]);
            let b = dipole_load(&t, hz, point, moment).unwrap();
            assert_eq!(b.len(), order.functions());
            // Each Whitney value is a few products of ∇λ's, so the rounding is that of
            // |c₀| max|∇λ| Σ|I l| a few times over.
            let g = t.grads().iter().flatten().fold(0.0f64, |m, g| m.max(g.abs()));
            let tol = 64.0 * f64::EPSILON * c0.norm() * g * moment.iter().map(|m| m.norm()).sum::<f64>();
            for a in 0..4 {
                let want = c0 * along(t.grads()[a], &moment);
                assert!((gradient_sum(&t, &b, a) - want).norm() < tol, "{order:?} {a}");
            }
            let outside = add(t.corners()[0], sub(t.corners()[0], t.corners()[3]));
            assert!(dipole_load(&t, hz, outside, moment).is_err());
        }
    }

    #[test]
    fn hostile_sources_are_refused() {
        let t = tet(Order::One);
        let e = [c(1.0), c(0.0), c(0.0)];
        assert!(PlaneWave::new(1e9, [1.0, 0.0, 0.0], e).is_err(), "not transverse");
        // Near the largest numbers: along the direction refused, across it accepted.
        let big = 1.4e308;
        assert!(PlaneWave::new(1e9, [1.0, 1.0, 0.0], [c(big), c(big), c(0.0)]).is_err(), "longitudinal");
        assert!(PlaneWave::new(1e9, [1.0, 1.0, 0.0], [c(big), c(-big), c(0.0)]).is_ok(), "transverse");
        // A small part along the direction beside a large one across it is still refused.
        assert!(PlaneWave::new(1e9, [1.0, 0.0, 0.0], [c(1e-200), c(1e200), c(0.0)]).is_err(), "leans");
        assert!(PlaneWave::new(1e9, [1.0, 0.0, 0.0], [c(0.0), c(1e200), c(0.0)]).is_ok(), "across");
        // A direction near the largest or the smallest numbers is that of [1, 0, 0].
        let along_x = PlaneWave::new(1e9, [1.0, 0.0, 0.0], [c(0.0), c(0.0), c(1.0)]).unwrap();
        for x in [1e200, 1e-200, f64::MAX, 5e-324] {
            assert_eq!(PlaneWave::new(1e9, [x, 0.0, 0.0], [c(0.0), c(0.0), c(1.0)]).unwrap(), along_x, "{x}");
        }
        assert!(PlaneWave::new(1e9, [f64::NAN, 0.0, 0.0], e).is_err());
        assert!(PlaneWave::new(1e9, [0.0; 3], e).is_err());
        assert!(PlaneWave::new(0.0, [0.0, 0.0, 1.0], e).is_err());
        assert!(PlaneWave::new(f64::NAN, [0.0, 0.0, 1.0], e).is_err());
        assert!(PlaneWave::new(1e9, [0.0, 0.0, 1.0], [c(f64::INFINITY), c(0.0), c(0.0)]).is_err());
        // 1 m elements at 30 GHz: φ of hundreds of radians.
        let fast = PlaneWave::new(3e10, [0.0, 0.0, 1.0], e).unwrap();
        assert!(matches!(fast.load(&t, VACUUM, [c(4.0); 3]), Err(Error::NotSupported(_))));
        assert!(dipole_load(&t, 1e9, [f64::NAN; 3], e).is_err());
        assert!(dipole_load(&t, -1.0, t.point([0.25; 4]), e).is_err());
        let huge = PlaneWave::new(1e6, [0.0, 0.0, 1.0], [c(1e307), c(0.0), c(0.0)]).unwrap();
        assert!(huge.load(&t, VACUUM, [c(1e10); 3]).is_err());
    }
}
