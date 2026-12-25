//! Named coordinate systems: a rectangular or cylindrical set of axes placed in the model.
//!
//! A system is what other definitions and the results refer to by name when they need directions
//! other than the global ones. It is given by an origin, its axis 3 and the direction that starts
//! its axis 1:
//! - **rectangular**: axes 1, 2, 3 are x, y, z, the same everywhere. z is the axis, x is `zero`
//!   made perpendicular to it, and y = z × x.
//! - **cylindrical**: axes 1, 2, 3 are r, θ, z. z is the axis through the origin; at a point p,
//!   with d its offset from the axis, r = d / |d| and θ = z × r, the radial and tangential
//!   directions a cylindrical support holds ([`crate::BoundaryCondition::Cylindrical`]). `zero`
//!   only says where θ = 0 is, so the r, θ, z components at a point do not depend on it.
//!
//! Both are right-handed. **On the axis** of a cylindrical system there is no r and no θ: a point
//! there has no directions ([`CoordinateSystem::directions_at`] gives `None`) and each user decides
//! what that means for it. A system is fixed in space: it does not turn with the part.
//!
//! The axes at a point give the components of a vector as v′ = R v and of a tensor as
//! σ′ = R σ Rᵀ, the rows of R being the directions (S. P. Timoshenko and J. N. Goodier, *Theory of
//! Elasticity*, 3rd ed., McGraw-Hill, 1970).
//!
//! A system may be **taken from a face** of the design. The face is kept beside the placement, so
//! the engine places the system again when the design changes ([`crate::Model::name_uses`] lists
//! the face, and a renamed face is followed).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::bcs::{cross, dot, unit};
use crate::{Entity, Error, GeometryRef, Model, Result, context, insert_new, remove_existing, replace_existing};

/// A point closer to a cylindrical system's axis than this fraction of the largest radius it is
/// compared with is on the axis.
pub const ON_AXIS: f64 = 1e-9; // unit-factors: relative to the largest radius

/// The smallest sine of the angle between a system's axis and its `zero` direction. Below it the
/// perpendicular part of `zero`, a difference of nearly equal numbers, keeps fewer than about ten
/// of a double's sixteen digits.
const MIN_SINE: f64 = 1e-6; // unit-factors: the sine of an angle

/// A direction this close to unit length is kept bit for bit, so a system read back from a file
/// equals the one written.
const UNIT_ROUND_OFF: f64 = 1e-12; // unit-factors: the length of a direction vector

/// The kind of axes a system has.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CoordinateSystemKind {
    Rectangular,
    Cylindrical,
}

impl CoordinateSystemKind {
    pub fn name(self) -> &'static str {
        match self {
            CoordinateSystemKind::Rectangular => "rectangular",
            CoordinateSystemKind::Cylindrical => "cylindrical",
        }
    }

    /// The letters of axes 1, 2 and 3 in ids and drawings: `t` for θ, which the bitmap font of a
    /// headless picture does not have.
    pub fn letters(self) -> [&'static str; 3] {
        match self {
            CoordinateSystemKind::Rectangular => ["x", "y", "z"],
            CoordinateSystemKind::Cylindrical => ["r", "t", "z"],
        }
    }
}

/// A named coordinate system ([module docs](self)). The origin is in metres.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CoordinateSystem {
    #[serde(rename = "type")]
    pub kind: CoordinateSystemKind,
    pub origin: [f64; 3],
    /// Axis 3 (z), a unit vector once the system is in a model.
    pub axis: [f64; 3],
    /// Axis 1 (x) of a rectangular system, θ = 0 of a cylindrical one: a unit vector
    /// perpendicular to `axis` once the system is in a model.
    pub zero: [f64; 3],
    /// The face of the design the origin and the axis are taken from, if any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub face: Option<GeometryRef>,
}

/// The offset of point `x` from the line through `origin` along the unit vector `axis`:
/// d = (x − o) − ((x − o) · a) a.
pub(crate) fn offset_from_axis(x: [f64; 3], origin: [f64; 3], axis: [f64; 3]) -> [f64; 3] {
    let d = [x[0] - origin[0], x[1] - origin[1], x[2] - origin[2]];
    let along = dot(d, axis);
    [d[0] - along * axis[0], d[1] - along * axis[1], d[2] - along * axis[2]]
}

/// The global direction to start axis 1 from when none is given: the first of X, Y, Z that is
/// farthest from `axis`.
fn default_zero(axis: [f64; 3]) -> [f64; 3] {
    let size = axis.map(f64::abs);
    if size[0] <= size[1] && size[0] <= size[2] {
        [1.0, 0.0, 0.0]
    } else if size[1] <= size[2] {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    }
}

impl CoordinateSystem {
    /// A system with its axis along `axis` (any length) through `origin` and axis 1 along the
    /// part of `zero` perpendicular to it (`None`: from the first of the global X, Y and Z
    /// farthest from the axis).
    pub fn new(kind: CoordinateSystemKind, origin: [f64; 3], axis: [f64; 3], zero: Option<[f64; 3]>) -> Result<CoordinateSystem> {
        let zero = zero.unwrap_or_else(|| unit(axis).map_or([1.0, 0.0, 0.0], default_zero));
        CoordinateSystem { kind, origin, axis, zero, face: None }.checked()
    }

    /// The system with its origin checked and its directions made perpendicular unit vectors; one
    /// that has them already is kept bit for bit.
    fn checked(self) -> Result<CoordinateSystem> {
        crate::check_coordinates(&self.origin)?;
        if let Some(face) = &self.face
            && !matches!(face.entity, Entity::Face(_))
        {
            return Err(Error::Invalid(format!("a coordinate system is taken from a face, not from the {face}")));
        }
        let direction = |what: &str, v: [f64; 3]| -> Result<[f64; 3]> {
            let u = unit(v).ok_or_else(|| Error::Invalid(format!("the {what} must be a finite, non-zero vector, got {v:?}")))?;
            Ok(if (dot(v, v).sqrt() - 1.0).abs() <= UNIT_ROUND_OFF { v } else { u })
        };
        let axis = direction("axis", self.axis)?;
        let zero = direction("`zero` direction", self.zero)?;
        let along = dot(zero, axis);
        if along.abs() <= UNIT_ROUND_OFF {
            return Ok(CoordinateSystem { axis, zero, ..self });
        }
        let across = [0, 1, 2].map(|k| zero[k] - along * axis[k]);
        if !(dot(across, across).sqrt() >= MIN_SINE) {
            return Err(Error::Invalid("the `zero` direction must not be along the axis".into()));
        }
        // Once more: the first pass leaves a round-off along the axis that grows as the two
        // directions approach each other.
        let zero = unit(across).and_then(|u| {
            let rest = dot(u, axis);
            unit([0, 1, 2].map(|k| u[k] - rest * axis[k]))
        });
        let zero = zero.ok_or_else(|| Error::Invalid("the `zero` direction must not be along the axis".into()))?;
        Ok(CoordinateSystem { axis, zero, ..self })
    }

    /// The distance of `x` from the axis of a cylindrical system, or from the z axis of a
    /// rectangular one.
    pub fn radius(&self, x: [f64; 3]) -> f64 {
        let d = offset_from_axis(x, self.origin, self.axis);
        dot(d, d).sqrt()
    }

    /// The unit directions of axes 1, 2 and 3 at point `x`, in global components. `None` for a
    /// point on the axis of a cylindrical system: nearer to it than [`ON_AXIS`] of `largest`, the
    /// largest radius among the points the caller compares (the whole mesh, for results).
    pub fn directions_at(&self, x: [f64; 3], largest: f64) -> Option<[[f64; 3]; 3]> {
        let first = match self.kind {
            CoordinateSystemKind::Rectangular => self.zero,
            CoordinateSystemKind::Cylindrical => {
                let d = offset_from_axis(x, self.origin, self.axis);
                let radius = dot(d, d).sqrt();
                if !(radius > ON_AXIS * largest) {
                    return None;
                }
                d.map(|c| c / radius)
            }
        };
        Some([first, cross(self.axis, first), self.axis])
    }
}

impl Model {
    pub fn coordinate_systems(&self) -> &BTreeMap<String, CoordinateSystem> {
        &self.coordinate_systems
    }

    pub fn coordinate_system(&self, name: &str) -> Option<&CoordinateSystem> {
        self.coordinate_systems.get(name)
    }

    pub fn add_coordinate_system(&mut self, name: &str, system: CoordinateSystem) -> Result<()> {
        let system = system.checked().map_err(|e| context("coordinate system", name, e))?;
        insert_new(&mut self.coordinate_systems, "coordinate system", name, system)
    }

    pub fn replace_coordinate_system(&mut self, name: &str, system: CoordinateSystem) -> Result<()> {
        let system = system.checked().map_err(|e| context("coordinate system", name, e))?;
        replace_existing(&mut self.coordinate_systems, "coordinate system", name, system)
    }

    pub fn remove_coordinate_system(&mut self, name: &str) -> Result<()> {
        remove_existing(&mut self.coordinate_systems, "coordinate system", name).map(|_| ())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const Z: [f64; 3] = [0.0, 0.0, 1.0];

    fn close(a: [f64; 3], b: [f64; 3]) -> bool {
        (0..3).all(|k| (a[k] - b[k]).abs() < 1e-14)
    }

    /// The directions at any point are a right-handed orthonormal triad, for skew axes too.
    #[test]
    fn directions_are_right_handed_and_orthonormal() {
        for kind in [CoordinateSystemKind::Rectangular, CoordinateSystemKind::Cylindrical] {
            for (axis, zero) in [(Z, None), ([1.0, 2.0, -3.0], None), ([1e-3, 5e8, 2.0], Some([1.0, 1.0, 1.0])), ([0.0, -4.0, 0.0], Some(Z))] {
                let s = CoordinateSystem::new(kind, [0.1, -0.2, 0.3], axis, zero).unwrap();
                let d = s.directions_at([1.0, 2.0, 0.5], 3.0).unwrap();
                for i in 0..3 {
                    for j in 0..3 {
                        let want = if i == j { 1.0 } else { 0.0 };
                        assert!((dot(d[i], d[j]) - want).abs() < 1e-14, "{kind:?} {axis:?}: {i}·{j}");
                    }
                }
                assert!(close(cross(d[0], d[1]), d[2]), "{kind:?} {axis:?} is left-handed");
            }
        }
    }

    /// About Z: r points away from the axis and θ is counter-clockwise, wherever θ = 0 is.
    #[test]
    fn cylindrical_directions_do_not_depend_on_zero() {
        let h = 0.5f64.sqrt();
        for zero in [None, Some([0.0, 1.0, 0.0]), Some([-1.0, 3.0, 7.0])] {
            let s = CoordinateSystem::new(CoordinateSystemKind::Cylindrical, [0.0; 3], [0.0, 0.0, 2.0], zero).unwrap();
            let d = s.directions_at([3.0, 3.0, 9.0], 5.0).unwrap();
            assert!(close(d[0], [h, h, 0.0]) && close(d[1], [-h, h, 0.0]) && close(d[2], Z), "{d:?}");
        }
    }

    #[test]
    fn a_point_on_the_axis_has_no_cylindrical_directions() {
        let axis = [1.0, 1.0, 1.0];
        let c = CoordinateSystem::new(CoordinateSystemKind::Cylindrical, [0.0; 3], axis, None).unwrap();
        assert!(c.directions_at([2.0, 2.0, 2.0], 1.0).is_none());
        assert!(c.directions_at([2.0, 2.0, 2.1], 1.0).is_some());
        // A model of points on the axis alone.
        assert!(c.directions_at([0.0; 3], 0.0).is_none());
        let r = CoordinateSystem::new(CoordinateSystemKind::Rectangular, [0.0; 3], axis, None).unwrap();
        assert!(r.directions_at([2.0, 2.0, 2.0], 1.0).is_some());
    }

    #[test]
    fn bad_systems_are_refused() {
        let kind = CoordinateSystemKind::Cylindrical;
        for (origin, axis, zero) in [
            ([0.0; 3], [0.0; 3], None),
            ([0.0; 3], [f64::NAN, 0.0, 1.0], None),
            ([0.0; 3], [f64::INFINITY, 0.0, 1.0], None),
            ([f64::NAN, 0.0, 0.0], Z, None),
            ([1e300, 0.0, 0.0], Z, None),
            ([0.0; 3], Z, Some([0.0; 3])),
            ([0.0; 3], Z, Some([0.0, 0.0, -5.0])),
            ([0.0; 3], Z, Some([1e-9, 0.0, 1.0])),
        ] {
            assert!(CoordinateSystem::new(kind, origin, axis, zero).is_err(), "{origin:?} {axis:?} {zero:?}");
        }
        let mut m = Model::default();
        let on_body = CoordinateSystem { kind, origin: [0.0; 3], axis: Z, zero: [1.0, 0.0, 0.0], face: Some(GeometryRef::body("B").unwrap()) };
        assert!(m.add_coordinate_system("C", on_body).is_err());
    }

    /// Definition, name tracking, rename, deletion and a file round trip, bit for bit.
    #[test]
    fn a_system_is_a_definition_like_the_others() {
        let mut m = Model::default();
        let mut s = CoordinateSystem::new(CoordinateSystemKind::Cylindrical, [0.01, 0.0, 0.0], [1.0, 2.0, 3.0], None).unwrap();
        s.face = Some(GeometryRef::face("Hub", "F3:bore").unwrap());
        m.add_coordinate_system("Bore", s.clone()).unwrap();
        assert!(m.add_coordinate_system("Bore", s.clone()).is_err());
        assert_eq!(m.coordinate_system("Bore"), Some(&s));
        assert!(m.name_uses().iter().any(|u| u.owner == "coordinate system `Bore`"));
        let moved = m.rename_entity(&GeometryRef::face("Hub", "F3:bore").unwrap(), &GeometryRef::face("Hub", "F4:bore").unwrap()).unwrap();
        assert_eq!(moved, 1);
        m.rename(crate::rename::Kind::CoordinateSystem, "Bore", "Axis").unwrap();
        let read: Model = serde_json::from_str(&serde_json::to_string(&m).unwrap()).unwrap();
        assert_eq!(read, m);
        assert_eq!(read.coordinate_system("Axis").unwrap().axis, s.axis);
        // Millimetres and back: only the origin is a length.
        let mm = m.converted(&|q, v| Some(if q == crate::units::Quantity::Length { v * 1000.0 } else { v })).unwrap();
        assert_eq!(mm.coordinate_system("Axis").unwrap().origin, [10.0, 0.0, 0.0]);
        assert_eq!(mm.coordinate_system("Axis").unwrap().zero, s.zero);
        m.remove_coordinate_system("Axis").unwrap();
        assert!(m.remove_coordinate_system("Axis").is_err());
        // A model without one is written as before.
        assert!(!serde_json::to_string(&Model::default()).unwrap().contains("coordinate_systems"));
    }
}
