//! Linear and circular patterns of a part instance.
//!
//! An [`InstancePattern`] is a definition: which instance is repeated, how many times, and how one
//! copy follows from the one before it. The geometry layer makes the copies whenever the design is
//! opened or cut again (after its partitions, midsurfaces and virtual topology), so each copy has
//! the cells and face names its source has at that moment. Copy `k` of `n` (the original is 1) of
//! pattern `P` is tagged `P:k`: its bodies are named `<body> (P:k)`, with the cell path after the
//! tag (`Base/a` → `Base (P:2)/a`), and its instance id is `<id>@P:k`.
//!
//! The rigid motion of a circular pattern is Rodrigues' rotation formula, R = cos θ I +
//! sin θ \[u\]× + (1 − cos θ) u uᵀ (O. Rodrigues, J. Math. Pures Appl. 5:380–440, 1840), with the
//! sine and cosine of `libm`, so a copy is the same on every platform.

use serde::{Deserialize, Serialize};

use crate::geometry::MAX_GEOMETRY_NAME_LEN;
use crate::{Error, MAX_COORD, Model, Result, check_coordinates, check_name, context};

/// Most patterns a model holds.
pub const MAX_PATTERNS: usize = 256;
/// Most instances one pattern makes, the original included.
pub const MAX_PATTERN_COUNT: u32 = 1000;
/// How each instance of a pattern is placed from the one before it.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum PatternLayout {
    /// Moved by `spacing` along `direction` (of any length); a negative spacing goes the other way.
    Linear { direction: [f64; 3], spacing: f64 },
    /// Turned by `step` radians about the axis through `point` along `axis` (right-handed).
    Circular { point: [f64; 3], axis: [f64; 3], step: f64 },
}

/// A pattern: copies of a part instance and, for a sub-assembly, of the instances in it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InstancePattern {
    pub name: String,
    /// The id of the instance repeated ([`crate::PartInstance::id`]).
    pub instance: String,
    /// How many instances the pattern has, the original included.
    pub count: u32,
    pub layout: PatternLayout,
}

/// The rigid motion from a pattern's original to one of its copies: a 4×4 row-major matrix, its
/// translation in the model's (or the geometry's) length unit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Motion(pub [f64; 16]);

impl Motion {
    pub fn vector(&self, v: [f64; 3]) -> [f64; 3] {
        let t = &self.0;
        [t[0] * v[0] + t[1] * v[1] + t[2] * v[2], t[4] * v[0] + t[5] * v[1] + t[6] * v[2], t[8] * v[0] + t[9] * v[1] + t[10] * v[2]]
    }

    pub fn point(&self, p: [f64; 3]) -> [f64; 3] {
        let r = self.vector(p);
        [r[0] + self.0[3], r[1] + self.0[7], r[2] + self.0[11]]
    }

    /// `placement` (a 4×4 row-major rigid transform) carried by this motion.
    pub fn placed(&self, placement: &[f64; 16]) -> [f64; 16] {
        let p = placement;
        let x = self.vector([p[0], p[4], p[8]]);
        let y = self.vector([p[1], p[5], p[9]]);
        let z = self.vector([p[2], p[6], p[10]]);
        let o = self.point([p[3], p[7], p[11]]);
        [x[0], y[0], z[0], o[0], x[1], y[1], z[1], o[1], x[2], y[2], z[2], o[2], 0.0, 0.0, 0.0, 1.0]
    }
}

/// `v` at unit length, whatever its own (its largest component is taken out first, so no square
/// overflows or vanishes).
fn unit(what: &str, v: [f64; 3]) -> Result<[f64; 3]> {
    let largest = v.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
    if !v.iter().all(|c| c.is_finite()) || largest == 0.0 {
        return Err(Error::Invalid(format!("the {what} must be a finite, non-zero vector")));
    }
    let v = v.map(|c| c / largest);
    let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    Ok(v.map(|c| c / len))
}

impl InstancePattern {
    /// Check the pattern, its lengths in metres: [`Self::check_definition`], and that every copy stays in
    /// the model's range.
    pub fn check(&self) -> Result<()> {
        self.check_definition()?;
        match self.layout {
            // The last copy is `count − 1` spacings from the original.
            PatternLayout::Linear { spacing, .. } if !(spacing.abs() * f64::from(self.count.saturating_sub(1)) <= MAX_COORD) => {
                let e = Error::Invalid("the spacing must keep the copies in the model's range".into());
                Err(context("pattern", &self.name, e))
            }
            PatternLayout::Linear { .. } => Ok(()),
            PatternLayout::Circular { point, .. } => check_coordinates(&point).map_err(|e| context("pattern", &self.name, e)),
        }
    }

    /// Check what does not depend on the length unit: the name, the instance id, the count, the direction or
    /// axis, and that no copy lies on the original.
    pub fn check_definition(&self) -> Result<()> {
        check_name("pattern", &self.name)?;
        let invalid = |m: String| context("pattern", &self.name, Error::Invalid(m));
        if self.instance.is_empty() || self.instance.len() > MAX_GEOMETRY_NAME_LEN || self.instance.chars().any(char::is_control) {
            return Err(invalid("it needs the id of an instance".into()));
        }
        if !(2..=MAX_PATTERN_COUNT).contains(&self.count) {
            return Err(invalid(format!("the count, the original included, must be 2 to {MAX_PATTERN_COUNT}, got {}", self.count)));
        }
        match self.layout {
            PatternLayout::Linear { direction, spacing } => {
                unit("direction", direction).map_err(|e| context("pattern", &self.name, e))?;
                if spacing == 0.0 || !spacing.is_finite() {
                    return Err(invalid("the spacing must be finite and not zero".into()));
                }
            }
            PatternLayout::Circular { point, axis, step } => {
                unit("axis", axis).map_err(|e| context("pattern", &self.name, e))?;
                if !point.iter().all(|c| c.is_finite()) {
                    return Err(invalid("the point on the axis must be finite".into()));
                }
                // A full ring of `count` turns by (count − 1)/count of a turn to its last copy.
                if step == 0.0 || !(step.abs() * f64::from(self.count - 1) < std::f64::consts::TAU) {
                    return Err(invalid(
                        "the angle between two copies must be finite, not zero, and leave the last copy short of a full turn, where it would lie on the original".into(),
                    ));
                }
            }
        }
        Ok(())
    }

    /// The motion from the original to the instance `steps` places after it (1: the first copy).
    /// Each is made from the original, so round-off does not build up along the pattern.
    pub fn motion(&self, steps: u32) -> Result<Motion> {
        let k = f64::from(steps);
        Ok(Motion(match self.layout {
            PatternLayout::Linear { direction, spacing } => {
                let t = unit("direction", direction)?.map(|c| c * (spacing * k));
                [1.0, 0.0, 0.0, t[0], 0.0, 1.0, 0.0, t[1], 0.0, 0.0, 1.0, t[2], 0.0, 0.0, 0.0, 1.0]
            }
            PatternLayout::Circular { point, axis, step } => {
                let [x, y, z] = unit("axis", axis)?;
                let (sin, cos) = (libm::sin(step * k), libm::cos(step * k));
                let v = 1.0 - cos;
                let turn = Motion([
                    cos + x * x * v,
                    x * y * v - z * sin,
                    x * z * v + y * sin,
                    0.0,
                    y * x * v + z * sin,
                    cos + y * y * v,
                    y * z * v - x * sin,
                    0.0,
                    z * x * v - y * sin,
                    z * y * v + x * sin,
                    cos + z * z * v,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    1.0,
                ]);
                // The axis stays where it is: x ↦ R (x − p) + p.
                let turned = turn.vector(point);
                let mut m = turn.0;
                m[3] = point[0] - turned[0];
                m[7] = point[1] - turned[1];
                m[11] = point[2] - turned[2];
                m
            }
        }))
    }

    /// Whether the copies are turned, not only moved.
    pub fn turns(&self) -> bool {
        matches!(self.layout, PatternLayout::Circular { .. })
    }

    /// The tag of the copy `steps` places after the original: `Bolts:2` for the first.
    pub fn tag(&self, steps: u32) -> String {
        format!("{}:{}", self.name, u64::from(steps) + 1)
    }
}

/// The name on the copy tagged `tag` of `body`, which is one of the bodies `roots` or a cell or
/// midsurface of one (`Base/a` of `Base` → `Base (Bolts:2)/a`); `None` when it is of none of them.
pub fn copied_body(body: &str, roots: &[String], tag: &str) -> Option<String> {
    roots
        .iter()
        .filter_map(|root| {
            let rest = body.strip_prefix(root.as_str())?;
            (rest.is_empty() || rest.starts_with('/')).then_some((root, rest))
        })
        .max_by_key(|(root, _)| root.len())
        .map(|(root, rest)| format!("{root} ({tag}){rest}"))
}

impl Model {
    /// The instance patterns, in the order they were made (a later one may repeat a copy of an
    /// earlier one).
    pub fn instance_patterns(&self) -> &[InstancePattern] {
        &self.instance_patterns
    }

    /// Add a pattern after the others. Whether the design has its instance is found when the
    /// copies are made.
    ///
    /// The model's lengths may be in another unit than metres while a command runs, so the range of the
    /// pattern's is the caller's to check, in metres ([`InstancePattern::check`]).
    pub fn add_instance_pattern(&mut self, pattern: InstancePattern) -> Result<()> {
        pattern.check_definition()?;
        if self.instance_patterns.iter().any(|p| p.name == pattern.name) {
            return Err(Error::Invalid(format!("pattern `{}` already exists", pattern.name)));
        }
        if self.instance_patterns.len() >= MAX_PATTERNS {
            return Err(Error::Limit(format!("a model holds at most {MAX_PATTERNS} instance patterns")));
        }
        self.instance_patterns.push(pattern);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::check_rigid_transform;

    fn circular(count: u32, step: f64) -> InstancePattern {
        let layout = PatternLayout::Circular { point: [1.0, 2.0, 3.0], axis: [1.0, 1.0, 2.0], step };
        InstancePattern { name: "Bolts".into(), instance: "1".into(), count, layout }
    }

    fn linear(direction: [f64; 3], spacing: f64) -> InstancePattern {
        InstancePattern { name: "Row".into(), instance: "1".into(), count: 3, layout: PatternLayout::Linear { direction, spacing } }
    }

    /// Every motion is rigid, leaves the axis in place and a full turn comes back to the start.
    #[test]
    fn a_circular_motion_turns_about_its_axis() {
        let p = circular(7, std::f64::consts::TAU / 7.0);
        let far = |a: [f64; 3], b: [f64; 3]| (0..3).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max);
        let x = [4.0, -1.0, 0.5];
        for k in 1..7 {
            let m = p.motion(k).unwrap();
            check_rigid_transform(&m.0).unwrap();
            assert!(far(m.point([2.0, 3.0, 5.0]), [2.0, 3.0, 5.0]) < 1e-13, "a point of the axis stays");
            assert!(far(m.point(x), x) > 0.1);
            // One step after another is the same motion.
            assert!(far(p.motion(1).unwrap().point(m.point(x)), p.motion(k + 1).unwrap().point(x)) < 1e-13);
        }
        assert!(far(p.motion(7).unwrap().point(x), x) < 1e-13, "seven sevenths of a turn");
        // A quarter turn about z takes x to y (right-handed).
        let z = PatternLayout::Circular { point: [0.0; 3], axis: [0.0, 0.0, 5.0], step: std::f64::consts::FRAC_PI_2 };
        let quarter = InstancePattern { layout: z, ..circular(4, 1.0) }.motion(1).unwrap();
        assert!(far(quarter.vector([1.0, 0.0, 0.0]), [0.0, 1.0, 0.0]) < 1e-15);
        assert!(far(Motion(quarter.placed(&quarter.0)).vector([1.0, 0.0, 0.0]), [-1.0, 0.0, 0.0]) < 1e-15);
    }

    #[test]
    fn a_linear_motion_moves_by_the_spacing() {
        assert_eq!(linear([0.0, 3.0, 0.0], -0.5).motion(2).unwrap().point([1.0, 1.0, 1.0]), [1.0, 0.0, 1.0]);
    }

    #[test]
    fn copies_are_named_after_their_root_body() {
        let roots = ["Base".to_string(), "Base (Row:2)".to_string()];
        let name = |b: &str| copied_body(b, &roots, "Ring:3");
        assert_eq!(name("Base").as_deref(), Some("Base (Ring:3)"));
        assert_eq!(name("Base/a/b1").as_deref(), Some("Base (Ring:3)/a/b1"));
        assert_eq!(name("Base (Row:2)/a").as_deref(), Some("Base (Row:2) (Ring:3)/a"));
        assert_eq!((name("Base.1"), name("Lid")), (None, None));
    }

    /// Patterns are saved, read back and converted; bad ones are refused.
    #[test]
    fn patterns_are_kept_converted_and_checked() {
        let mut m = Model::default();
        m.add_instance_pattern(circular(6, 1.0)).unwrap();
        m.add_instance_pattern(linear([1.0, 0.0, 0.0], 0.25)).unwrap();
        for bad in [
            circular(6, 1.0),
            InstancePattern { name: "9".into(), ..circular(6, 1.0) },
            InstancePattern { name: "A".into(), instance: String::new(), ..circular(6, 1.0) },
            InstancePattern { name: "A".into(), ..circular(1, 1.0) },
            InstancePattern { name: "A".into(), ..circular(MAX_PATTERN_COUNT + 1, 1.0) },
            InstancePattern { name: "A".into(), ..circular(3, 0.0) },
            InstancePattern { name: "A".into(), ..circular(3, 7.0) },
            InstancePattern { name: "A".into(), ..circular(3, f64::NAN) },
            InstancePattern { name: "A".into(), ..linear([0.0; 3], 1.0) },
            InstancePattern { name: "A".into(), ..linear([f64::INFINITY, 0.0, 0.0], 1.0) },
            InstancePattern { name: "A".into(), ..linear([1.0, 0.0, 0.0], 0.0) },
            InstancePattern { name: "A".into(), ..linear([1.0, 0.0, 0.0], f64::NAN) },
            // Copies on the original: a whole turn a step, and half a turn twice.
            InstancePattern { name: "A".into(), ..circular(3, std::f64::consts::TAU) },
            InstancePattern { name: "A".into(), ..circular(3, std::f64::consts::PI) },
        ] {
            assert!(m.add_instance_pattern(bad.clone()).is_err(), "{bad:?}");
        }
        // The range is of the last copy, `count − 1` spacings away, in metres.
        assert!(linear([1.0, 0.0, 0.0], MAX_COORD).check().is_err());
        linear([1.0, 0.0, 0.0], 0.5 * MAX_COORD).check().unwrap();
        // A full ring, and a direction of any length.
        circular(3, std::f64::consts::TAU / 3.0).check().unwrap();
        for tiny in [1e-200, 1e200] {
            assert_eq!(linear([0.0, tiny, 0.0], 0.5).motion(1).unwrap().point([0.0; 3]), [0.0, 0.5, 0.0]);
        }
        assert_eq!(m.instance_patterns().len(), 2);
        let back: Model = serde_json::from_value(serde_json::to_value(&m).unwrap()).unwrap();
        assert_eq!(back, m);
        let doubled = m.converted(&|q, v| Some(if q == crate::units::Quantity::Length { 2.0 * v } else { v })).unwrap();
        assert_eq!(doubled.instance_patterns()[1].layout, PatternLayout::Linear { direction: [1.0, 0.0, 0.0], spacing: 0.5 });
        let PatternLayout::Circular { point, step, .. } = doubled.instance_patterns()[0].layout else { panic!("a circular pattern") };
        assert_eq!((point, step), ([2.0, 4.0, 6.0], 1.0));
    }
}
