//! A beam's cross-section as fibres: points of the section that stand for a part of its area, each
//! a material point in uniaxial stress, for sections whose material yields (R. L. Taylor, F. C.
//! Filippou, A. Saritas, F. Auricchio, *A mixed finite element method for beam and frame
//! problems*, Computational Mechanics 31:192–203, 2003).
//!
//! Walls and solid rectangles take Gauss–Legendre points in both directions, split at the centroid
//! axes; discs and tubes Gauss points along the radius on equal sectors. The rules give the area,
//! the second moments and the products of inertia exactly, so an elastic section of fibres is the
//! profile's own ([`fieldcraft_model::BeamProperties`]). Being split at the axes, a rectangle's, an
//! I's and a box's also give the first moments of the halves exactly, so their plastic moments, and
//! a tube's or a disc's within 0.7 %. Between first yield and there a rectangle's moment is within
//! 2.1 % of its moment–curvature curve.

use fieldcraft_model::BeamProfile;

use crate::quadrature::gauss_legendre;
use crate::{Error, Result};

/// A part of a cross-section: its place in the section's local axes (y along the profile's width,
/// z along its height, from the centroid) and its area.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fibre {
    pub y: f64,
    pub z: f64,
    pub area: f64,
}

/// Points along each half of a side, and through a wall.
const ALONG: usize = 4;
const THROUGH: usize = 2;
/// Sectors of a disc or tube.
const SECTORS: u32 = 16;

/// The Gauss points (place, weight) of `from`..`to`, split at 0 where it lies inside.
fn line(from: f64, to: f64, points: usize) -> Vec<(f64, f64)> {
    let split = if from < 0.0 && to > 0.0 { 0.0 } else { to };
    [(from, split), (split, to)]
        .into_iter()
        .filter(|(a, b)| b > a)
        .flat_map(|(a, b)| gauss_legendre(points).iter().map(move |&(x, w)| (0.5 * (a + b) + 0.5 * (b - a) * x, 0.5 * (b - a) * w)))
        .collect()
}

/// The fibres of a rectangle `y` by `z` with so many points along each.
fn rectangle(y: (f64, f64), z: (f64, f64), points: [usize; 2]) -> Vec<Fibre> {
    let across = line(z.0, z.1, points[1]);
    line(y.0, y.1, points[0]).iter().flat_map(|&(y, wy)| across.iter().map(move |&(z, wz)| Fibre { y, z, area: wy * wz })).collect()
}

/// The fibres of the ring between two radii.
fn ring(inner: f64, outer: f64, points: usize) -> Vec<Fibre> {
    let sector = 2.0 * std::f64::consts::PI / f64::from(SECTORS);
    let radii = line(inner, outer, points);
    (0..SECTORS)
        .flat_map(|k| {
            let angle = (f64::from(k) + 0.5) * sector;
            let (sin, cos) = (libm::sin(angle), libm::cos(angle));
            radii.iter().map(move |&(r, w)| Fibre { y: r * cos, z: r * sin, area: r * w * sector }).collect::<Vec<_>>()
        })
        .collect()
}

/// The fibres of a profile. A general one, given by its properties, has no shape to take them from.
pub fn fibres(profile: &BeamProfile) -> Result<Vec<Fibre>> {
    profile.validate().map_err(|e| Error::Invalid(e.to_string()))?;
    let half = |x: f64| (-0.5 * x, 0.5 * x);
    Ok(match *profile {
        BeamProfile::Rectangle { width, height } => rectangle(half(width), half(height), [ALONG, ALONG]),
        BeamProfile::Circle { radius } => ring(0.0, radius, ALONG),
        BeamProfile::Pipe { radius, thickness } => ring(radius - thickness, radius, THROUGH),
        BeamProfile::I { height, width, web, flange } => {
            let (top, inside) = (0.5 * height, 0.5 * height - flange);
            let mut out = rectangle(half(width), (inside, top), [ALONG, THROUGH]);
            out.extend(rectangle(half(width), (-top, -inside), [ALONG, THROUGH]));
            out.extend(rectangle(half(web), (-inside, inside), [THROUGH, ALONG]));
            out
        }
        BeamProfile::Box { width, height, thickness } => {
            let (top, inside) = (0.5 * height, 0.5 * height - thickness);
            let (side, within) = (0.5 * width, 0.5 * width - thickness);
            let mut out = rectangle((-side, side), (inside, top), [ALONG, THROUGH]);
            out.extend(rectangle((-side, side), (-top, -inside), [ALONG, THROUGH]));
            out.extend(rectangle((within, side), (-inside, inside), [THROUGH, ALONG]));
            out.extend(rectangle((-side, -within), (-inside, inside), [THROUGH, ALONG]));
            out
        }
        BeamProfile::General { .. } => {
            return Err(Error::NotSupported(
                "a yielding material on a beam with a general profile (its properties do not say where the area lies; give the shape)".into(),
            ));
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fibres_have_the_profiles_properties_and_plastic_moments() {
        let profiles = [
            (BeamProfile::Rectangle { width: 0.03, height: 0.05 }, 0.03 * 0.05 * 0.05 / 4.0, 1e-12),
            (BeamProfile::Circle { radius: 0.02 }, 4.0 / 3.0 * 0.02f64.powi(3), 7e-3),
            (BeamProfile::Pipe { radius: 0.02, thickness: 0.004 }, 4.0 / 3.0 * (0.02f64.powi(3) - 0.016f64.powi(3)), 7e-3),
            (BeamProfile::I { height: 0.1, width: 0.06, web: 0.005, flange: 0.008 }, 0.06 * 0.008 * 0.092 + 0.005 * 0.084 * 0.084 / 4.0, 1e-12),
            (BeamProfile::Box { width: 0.06, height: 0.1, thickness: 0.004 }, (0.06 * 0.1 * 0.1 - 0.052 * 0.092 * 0.092) / 4.0, 1e-12),
        ];
        for (profile, plastic, tolerance) in profiles {
            let f = fibres(&profile).unwrap();
            let p = profile.properties(0.3);
            let sum = |g: &dyn Fn(&Fibre) -> f64| f.iter().map(|x| g(x) * x.area).sum::<f64>();
            for (got, want) in [(sum(&|_| 1.0), p.area), (sum(&|x| x.z * x.z), p.iy), (sum(&|x| x.y * x.y), p.iz)] {
                assert!((got / want - 1.0).abs() < 1e-12, "{profile:?}: {got} against {want}");
            }
            for (got, scale) in [(sum(&|x| x.y), p.area * 0.05), (sum(&|x| x.z), p.area * 0.05), (sum(&|x| x.y * x.z), p.iy)] {
                assert!(got.abs() < 1e-12 * scale, "{profile:?}: {got}");
            }
            let got = sum(&|x| x.z.abs());
            assert!((got / plastic - 1.0).abs() < tolerance, "{profile:?}: plastic modulus {got} against {plastic}");
            assert!(f.iter().all(|x| x.area > 0.0));
        }
        let general = BeamProfile::General { area: 1e-3, iy: 1e-6, iz: 1e-6, torsion: 1e-6, shear_y: 8e-4, shear_z: 8e-4 };
        assert!(matches!(fibres(&general), Err(Error::NotSupported(_))));
    }
}
