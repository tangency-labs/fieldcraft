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
    /// The build direction given for step `step`'s contour, else the model's own ([`Session::own_build_direction`]), else global Z.
    pub fn build_direction(&self, step: &str) -> BuildDirection {
        self.given_build_direction(step).unwrap_or(BuildDirection::UP)
    }

    /// [`Session::build_direction`], refusing to choose between bodies printed in different directions.
    pub fn given_build_direction(&self, step: &str) -> Result<BuildDirection> {
        // One nobody gave is found again: bodies meshed since it was shown may be printed in another direction.
        let shown = self.results_view.as_ref().filter(|v| self.direction_given && v.step == step);
        let shown = shown.and_then(|v| v.contour).and_then(super::Field::build_direction);
        shown.map_or_else(|| self.own_build_direction(step), Ok)
    }

    /// The build direction the model has of itself: the axis of an axisymmetric model or a cyclic sector, that of the print face the design's
    /// bodies of step `step`'s result have (those a grid solve was given, else the meshed ones), or global Z. Which way up it is does not change the stress, so opposite ones agree.
    pub(crate) fn own_build_direction(&self, step: &str) -> Result<BuildDirection> {
        if let Some((axis, _)) = model_axis(&self.model) {
            return Ok(axis);
        }
        match self.latest_result(step).and_then(|(r, _)| r.grid()) {
            Some(grid) => self.printed_direction(|body| grid.bodies.iter().any(|b| b == body)),
            None => self.printed_direction(|body| !self.model.body_elements(body).is_empty()),
        }
    }

    /// The build direction the print faces of the design's bodies that are `solved` agree on, global Z without one.
    fn printed_direction(&self, solved: impl Fn(&str) -> bool) -> Result<BuildDirection> {
        let mut found: Option<(&str, BuildDirection)> = None;
        for body in self.design.iter().flat_map(|d| &d.bodies) {
            let Some(own) = self.design.as_ref().and_then(|d| d.build_direction(&body.name)) else { continue };
            if !solved(&body.name) {
                continue;
            }
            let n =
                own.map_err(|e| EngineError::invalid("direction", format!("is needed: the print face of body `{}` cannot be used: {e}", body.name)))?;
            let n = BuildDirection::new(n)?;
            match found {
                None => found = Some((&body.name, n)),
                // Print faces meant to be parallel differ by rounding alone ([`PARALLEL`]).
                Some((first, m)) if !m.along(n) => {
                    return Err(EngineError::invalid(
                        "direction",
                        format!("is needed: bodies `{first}` and `{}` are printed in different directions, and the field has one", body.name),
                    ));
                }
                Some(_) => {}
            }
        }
        Ok(found.map_or(BuildDirection::UP, |(_, n)| n))
    }

    /// Put the design just opened, the build direction shown following its print face.
    pub(crate) fn replace_design(&mut self, design: fieldcraft_geometry::Design) {
        self.design = Some(std::sync::Arc::new(design));
        self.follow_print_face();
    }

    /// The design changed (opened, undone or redone), or a step was solved with what is meshed by now: a build direction shown that nobody gave becomes the new design's
    /// own. When it has none to choose, the contour goes, so that the next request asks for a direction.
    pub(crate) fn follow_print_face(&mut self) {
        if self.direction_given || self.results_view.as_ref().and_then(|v| v.contour).and_then(super::Field::build_direction).is_none() {
            return;
        }
        let Some(step) = self.results_view.as_ref().map(|v| v.step.clone()) else { return };
        let own = self.own_build_direction(&step).ok().map(super::Field::AcrossLayers);
        if let Some(view) = &mut self.results_view {
            view.contour = own;
            if own.is_none() {
                (view.range_min, view.range_max) = (None, None);
            }
        }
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

    /// Shows the stress across the layers along `n`.
    fn show(s: &mut Session, n: BuildDirection) {
        s.results_view = Some(crate::results::ResultsView {
            step: "Load".into(),
            deformed: false,
            scale: None,
            contour: Some(crate::results::Field::AcrossLayers(n)),
            bands: crate::results::DEFAULT_BANDS,
            range_min: None,
            range_max: None,
            allowable: None,
            mode: 1,
            frame: None,
            animate: false,
            flow: None,
        });
    }

    /// Editing the step that meshed the part replays from before there was a mesh, when the direction is global Z: the
    /// one shown comes back with the mesh.
    #[test]
    fn an_edited_mesh_step_keeps_the_print_face_direction() {
        use fieldcraft_geometry::sample::{Plate, plate_design, with_print_face};
        use serde_json::json;
        let dir = std::env::temp_dir().join(format!("fieldcraft-print-face-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("plate.solidcraft");
        std::fs::write(&path, with_print_face(&plate_design(&Plate::default()).unwrap(), [1.0, 0.0, 0.0]).unwrap()).unwrap();
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        let body = s.design.as_ref().unwrap().bodies[0].name.clone();
        s.execute("mesh.tet.generate", &json!({"body": body, "size": 10})).unwrap();
        let own = s.own_build_direction("Load").unwrap();
        assert_ne!(own, BuildDirection::UP);
        show(&mut s, own);
        let mesh = s.journal.len() - 1;
        s.execute("edit.journal.step", &json!({"index": mesh, "params": {"body": body, "size": 12}})).unwrap();
        assert_eq!(s.build_direction("Load"), own);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// #802: the field takes the print face of the opened design, and follows it when the design is printed on another.
    #[test]
    fn the_print_face_is_the_default_direction() {
        use fieldcraft_geometry::sample::{Plate, plate_design, with_lost_print_face, with_print_face};
        use serde_json::json;
        let plate = plate_design(&Plate::default()).unwrap();
        let opened = |normal| fieldcraft_geometry::open_design(&with_print_face(&plate, normal).unwrap()).unwrap();
        let mut s = Session::default();
        s.replace_design(opened([1.0, 0.0, 0.0]));
        // Nothing of the body is meshed yet.
        assert_eq!(s.own_build_direction("Load").unwrap(), BuildDirection::UP);
        let body = s.design.as_ref().unwrap().bodies[0].name.clone();
        // A grid solve needs no mesh: its result names its bodies.
        assert!((s.printed_direction(|b| b == body).unwrap().vector()[0] + 1.0).abs() < 1e-12);
        s.execute("mesh.tet.generate", &json!({"body": body, "size": 10})).unwrap();
        let near = |s: &Session, v: [f64; 3]| {
            let n = s.build_direction("Load").vector();
            assert!(n.iter().zip(v).all(|(a, b)| (a - b).abs() < 1e-12), "{n:?}");
        };
        near(&s, [-1.0, 0.0, 0.0]);
        // One shown that nobody gave is not held on to.
        show(&mut s, BuildDirection::AXIS);
        near(&s, [-1.0, 0.0, 0.0]);
        let own = s.own_build_direction("Load").unwrap();
        show(&mut s, own);
        let before = s.snapshot();
        s.replace_design(opened([0.0, 0.0, -1.0]));
        near(&s, [0.0, 0.0, 1.0]);
        // Undo and redo bring back each design's own.
        let after = s.restore(before);
        near(&s, [-1.0, 0.0, 0.0]);
        s.restore(after);
        near(&s, [0.0, 0.0, 1.0]);
        // One given by hand stays, the design's own direction too.
        for given in [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
            show(&mut s, BuildDirection::new(given).unwrap());
            s.direction_given = true;
            s.replace_design(opened([1.0, 0.0, 0.0]));
            near(&s, given);
            s.replace_design(opened([0.0, 0.0, -1.0]));
        }
        // A print face that cannot be used leaves nothing to show the field along.
        s.direction_given = false;
        let lost = with_lost_print_face(&plate, [0.0, 0.0, -1.0]).unwrap();
        s.replace_design(fieldcraft_geometry::open_design(&lost).unwrap());
        assert_eq!(s.results_view.as_ref().unwrap().contour, None);
        let e = s.given_build_direction("Load").unwrap_err().to_string();
        assert!(e.contains("print face") && e.contains(&body), "{e}");
        s.replace_design(opened([1.0, 0.0, 0.0]));
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        assert!((bodies[0]["build_direction"][0].as_f64().unwrap() + 1.0).abs() < 1e-12, "{bodies}");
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
