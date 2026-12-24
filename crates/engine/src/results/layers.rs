//! The normal stress across the layers of a 3D-printed part: \(\sigma_n = \mathbf{n}\cdot\boldsymbol\sigma\cdot\mathbf{n}\)
//! along the build direction \(\mathbf{n}\), the direction the layers stack in (Cauchy's stress theorem:
//! S. P. Timoshenko and J. N. Goodier, Theory of Elasticity, 3rd ed., 1970, chapter 7). Tension
//! across the layers pulls them apart, a printed part's weakest direction.

use fieldcraft_model::{Extent, Model};

use crate::{EngineError, Result, Session};

/// The field's id.
pub const ID: &str = "stress_across_layers";

/// The components' decimals a build direction is named with, as a power of ten.
const NAME_ROUNDING: f64 = 1000.0; // unit-factors: three decimals of a unit vector's components, not a unit

/// Components of a build direction below this fraction of its largest are rounding, not a direction: a turn's sine or
/// cosine that should be zero comes out within half an ulp of π, about ε/2.
const NEGLIGIBLE: f64 = f64::EPSILON;

/// Two unit vectors whose cross product is within this are parallel: the rounding of making them unit vectors and
/// of the products.
const PARALLEL: f64 = 4.0 * f64::EPSILON;

/// A build direction: a unit vector, kept by its bits so that a field that has one can be compared
/// and hashed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct BuildDirection([u64; 3]);

impl BuildDirection {
    /// The axis of revolution of an axisymmetric model.
    pub const AXIS: BuildDirection = BuildDirection([0.0f64.to_bits(), 1.0f64.to_bits(), 0.0f64.to_bits()]);

    /// Global Z, up: the build direction when none is given.
    pub const UP: BuildDirection = BuildDirection([0.0f64.to_bits(), 0.0f64.to_bits(), 1.0f64.to_bits()]);

    /// The direction of `v`, of any length but zero.
    pub fn new(v: [f64; 3]) -> Result<BuildDirection> {
        let bad = || EngineError::invalid("direction", "must be a finite [x, y, z] that is not zero");
        // By the largest component first, so that no length overflows or underflows.
        let largest = v.iter().fold(0.0f64, |m, c| m.max(c.abs()));
        if !v.iter().all(|c| c.is_finite()) || largest <= 0.0 {
            return Err(bad());
        }
        let scaled = v.map(|c| c / largest).map(|c| if c.abs() < NEGLIGIBLE { 0.0 } else { c });
        let length = scaled.iter().map(|c| c * c).sum::<f64>().sqrt();
        if !(length.is_finite() && length > 0.0) {
            return Err(bad());
        }
        Ok(BuildDirection(scaled.map(|c| (c / length).to_bits())))
    }

    pub fn vector(self) -> [f64; 3] {
        self.0.map(f64::from_bits)
    }

    /// The normal stress along it of the stress (xx, yy, zz, xy, xz, yz).
    pub fn stress(self, t: &[f64; 6]) -> f64 {
        let [x, y, z] = self.vector();
        t[0] * x * x + t[1] * y * y + t[2] * z * z + 2.0 * (t[3] * x * y + t[4] * x * z + t[5] * y * z)
    }

    /// Whether it lies along `axis`, either way.
    fn along(self, axis: Self) -> bool {
        let ([a, b, c], [x, y, z]) = (self.vector(), axis.vector());
        [b * z - c * y, c * x - a * z, a * y - b * x].iter().all(|v| v.abs() <= PARALLEL)
    }

    /// This direction, if the stress across the layers of `model` can be taken along it.
    pub(crate) fn checked(self, model: &Model) -> Result<Self> {
        // Off the axis the angle to the radius and the hoop differs all around the body, and with it the stress: the
        // plane or the sector that is solved has only some of them.
        let Some((axis, what)) = model_axis(model).filter(|(axis, _)| !self.along(*axis)) else { return Ok(self) };
        Err(EngineError::invalid(
            "direction",
            format!(
                "of {what} must be its axis, {}: across any other the stress changes around the body (solve again if the model changed since it was solved)",
                axis.name()
            ),
        ))
    }

    /// `Z`, `-X` or `(0.6, 0, 0.8)`.
    pub fn name(self) -> String {
        let v = self.vector();
        for (k, axis) in ["X", "Y", "Z"].iter().enumerate() {
            match v.get(k) {
                Some(c) if *c == 1.0 => return (*axis).to_string(),
                Some(c) if *c == -1.0 => return format!("-{axis}"),
                _ => {}
            }
        }
        // Adding zero turns a rounded −0 into 0.
        let [x, y, z] = v.map(|c| (c * NAME_ROUNDING).round() / NAME_ROUNDING + 0.0);
        format!("({x}, {y}, {z})")
    }
}

/// The axis the model stands for a whole body around, with what the model is: an axisymmetric model's (global Y), or a
/// cyclic sector's.
fn model_axis(model: &Model) -> Option<(BuildDirection, &'static str)> {
    if model.sections().values().any(|s| s.kind.extent() == Some(Extent::Revolved)) {
        return Some((BuildDirection::AXIS, "an axisymmetric model"));
    }
    let cyclic = model.cyclic_symmetries().values().next()?;
    BuildDirection::new(cyclic.axis_direction).ok().map(|axis| (axis, "a cyclic sector"))
}

impl Session {
    /// The build direction step `step` is shown with, else the first one: global Z, or the axis of an axisymmetric model or a
    /// cyclic sector.
    pub fn build_direction(&self, step: &str) -> BuildDirection {
        let shown = self.results_view.as_ref().filter(|v| v.step == step).and_then(|v| v.contour).and_then(super::Field::build_direction);
        shown.unwrap_or(model_axis(&self.model).map_or(BuildDirection::UP, |(axis, _)| axis))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_direction_is_any_vector_but_zero() {
        assert_eq!(BuildDirection::new([0.0, 0.0, 25.0]).unwrap(), BuildDirection::UP);
        assert_eq!(BuildDirection::new([0.0, 0.0, 1e-300]).unwrap(), BuildDirection::UP);
        assert_eq!(BuildDirection::new([-1e300, 0.0, 0.0]).unwrap().name(), "-X");
        assert_eq!(BuildDirection::new([3.0, 0.0, 4.0]).unwrap().name(), "(0.6, 0, 0.8)");
        for bad in [[0.0; 3], [f64::NAN, 0.0, 1.0], [f64::INFINITY, 0.0, 0.0]] {
            assert!(BuildDirection::new(bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn the_stress_is_the_traction_along_the_direction() {
        let t = [10.0, -4.0, 7.0, 3.0, -2.0, 5.0];
        let along = |v| BuildDirection::new(v).unwrap().stress(&t);
        assert_eq!([along([1.0, 0.0, 0.0]), along([0.0, -1.0, 0.0]), along([0.0, 0.0, 1.0])], [10.0, -4.0, 7.0]);
        // Along (1, 1, 0)/√2: (σxx + σyy)/2 + τxy.
        assert!((along([1.0, 1.0, 0.0]) - 6.0).abs() < 1e-12);
        // Three perpendicular directions sum to the trace.
        let sum = along([1.0, 1.0, 1.0]) + along([1.0, -1.0, 0.0]) + along([1.0, 1.0, -2.0]);
        assert!((sum - 13.0).abs() < 1e-12, "{sum}");
    }
}
