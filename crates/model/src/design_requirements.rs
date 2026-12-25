//! Design requirements: the limits a part has to keep, stored with its model (the engine's
//! `model.requirement.*` and `results.requirements`).
//!
//! A requirement is one quantity of a solved step (a field's largest or smallest value over a set,
//! a reaction of a set, a natural frequency, a buckling load factor), one upper or lower limit, a
//! factor and the steps it holds for. The limit is the user's: none is built in. Nothing here is
//! read by a solver, so a requirement is left out of what a step's result depends on
//! ([`Model::step_inputs`]).
//!
//! **Factor.** The factor f makes a requirement harder, whichever side it is on. With v the value
//! and L the limit, met means
//!
//! | | L > 0 | L < 0 | L = 0 |
//! |---|---|---|---|
//! | upper limit | f v ≤ L | v ≤ f L | v ≤ 0 |
//! | lower limit | v ≥ f L | f v ≥ L | v ≥ 0 |
//!
//! so it multiplies a load effect that is bounded away from zero, and raises a capacity that must
//! be reached. **Margin.** The ratio of the two sides less one, 0 when the limit is just met: for an
//! upper limit above zero L / (f v) − 1, the margin of safety of NASA-STD-5020B (2021); for a lower
//! one v / (f L) − 1; negative limits mirror these. There is no ratio for a zero limit and for a
//! value on the safe side of zero: no margin then. Whether a requirement is met is decided by the
//! comparison above, never by the margin.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::{Error, MAX_NAME_LEN, Model, Result, check_coordinates, context, finite, insert_new, remove_existing, replace_existing, require};

/// Most characters of a requirement's source.
pub const MAX_SOURCE: usize = 500;
/// Most steps one requirement names.
pub const MAX_STEPS: usize = 1000;
/// The largest factor a requirement takes: a cap on hostile input.
pub const MAX_FACTOR: f64 = 1e9; // unit-factors: a cap on a factor, not a conversion
/// The highest mode a requirement names.
pub const MAX_MODE: u32 = 1_000_000;

/// Which end of a field over a set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Take {
    Max,
    Min,
}

/// A component of the reaction of a set, or the magnitude of its force or moment.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ReactionPart {
    Force,
    Fx,
    Fy,
    Fz,
    Moment,
    Mx,
    My,
    Mz,
}

impl ReactionPart {
    /// Whether it is a moment (else a force).
    pub fn is_moment(self) -> bool {
        matches!(self, ReactionPart::Moment | ReactionPart::Mx | ReactionPart::My | ReactionPart::Mz)
    }

    /// Its value in the vector (the force or the moment) it is a part of.
    pub fn of(self, v: [f64; 3]) -> f64 {
        match self {
            ReactionPart::Fx | ReactionPart::Mx => v[0],
            ReactionPart::Fy | ReactionPart::My => v[1],
            ReactionPart::Fz | ReactionPart::Mz => v[2],
            ReactionPart::Force | ReactionPart::Moment => {
                // Scaled, so that squaring neither overflows nor underflows.
                let scale = v.iter().fold(0.0f64, |m, c| m.max(c.abs()));
                if scale > 0.0 && scale.is_finite() { scale * v.iter().map(|c| (c / scale) * (c / scale)).sum::<f64>().sqrt() } else { scale }
            }
        }
    }
}

/// What a requirement limits.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum LimitedQuantity {
    /// The largest or smallest value of a nodal results field, by the engine's id
    /// (`displacement`, `von_mises`…), over a set's nodes, or over every node.
    Field {
        field: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        set: Option<String>,
        take: Take,
    },
    /// The reaction summed over a set; moments are about `about` (m), the origin when left out.
    Reaction {
        set: String,
        part: ReactionPart,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        about: Option<[f64; 3]>,
    },
    /// The natural frequency of a mode (from 1).
    Frequency { mode: u32 },
    /// The buckling load factor of a mode (from 1).
    Buckling { mode: u32 },
}

impl LimitedQuantity {
    pub fn set(&self) -> Option<&str> {
        match self {
            LimitedQuantity::Field { set, .. } => set.as_deref(),
            LimitedQuantity::Reaction { set, .. } => Some(set),
            LimitedQuantity::Frequency { .. } | LimitedQuantity::Buckling { .. } => None,
        }
    }

    pub(crate) fn set_mut(&mut self) -> Option<&mut String> {
        match self {
            LimitedQuantity::Field { set, .. } => set.as_mut(),
            LimitedQuantity::Reaction { set, .. } => Some(set),
            LimitedQuantity::Frequency { .. } | LimitedQuantity::Buckling { .. } => None,
        }
    }
}

/// Which side of the limit the value has to be on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Bound {
    /// At most the limit.
    Max,
    /// At least the limit.
    Min,
}

fn one() -> f64 {
    1.0
}

fn is_one(v: &f64) -> bool {
    *v == 1.0
}

/// A limit a part has to keep ([module docs](self)). The limit is in SI, in the unit of its
/// quantity.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DesignRequirement {
    pub quantity: LimitedQuantity,
    pub bound: Bound,
    pub limit: f64,
    #[serde(default = "one", skip_serializing_if = "is_one")]
    pub factor: f64,
    /// The steps it holds for; empty: every step that can give the quantity, later ones included.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub steps: Vec<String>,
    /// Where the limit comes from, in the user's words.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
}

/// A value against a requirement.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Assessment {
    pub met: bool,
    /// `None` where there is no ratio of the value to the limit; infinite for an infinite value.
    pub margin: Option<f64>,
}

impl DesignRequirement {
    /// `value` against the limit. `None` for a value that is not a number: nothing is known.
    pub fn assess(&self, value: f64) -> Option<Assessment> {
        if value.is_nan() {
            return None;
        }
        // A lower limit is the upper limit of the negated value.
        let (v, l) = match self.bound {
            Bound::Max => (value, self.limit),
            Bound::Min => (-value, -self.limit),
        };
        let f = self.factor;
        Some(if l > 0.0 {
            Assessment { met: f * v <= l, margin: (v > 0.0).then(|| l / (f * v) - 1.0) }
        } else if l < 0.0 {
            Assessment { met: v <= f * l, margin: Some(v / (f * l) - 1.0) }
        } else {
            Assessment { met: v <= 0.0, margin: None }
        })
    }

    pub fn validate(&self) -> Result<()> {
        finite("the limit", self.limit)?;
        if !(self.factor > 0.0 && self.factor <= MAX_FACTOR) {
            return Err(Error::Invalid(format!("the factor must be above 0 and at most {MAX_FACTOR:e}, got {}", self.factor)));
        }
        match &self.quantity {
            LimitedQuantity::Field { field, .. } => {
                if field.is_empty() || field.len() > MAX_NAME_LEN || !field.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
                    return Err(Error::Invalid("the field must be the id of a results field".into()));
                }
            }
            LimitedQuantity::Reaction { about: Some(p), .. } => check_coordinates(p)?,
            LimitedQuantity::Reaction { about: None, .. } => {}
            LimitedQuantity::Frequency { mode } | LimitedQuantity::Buckling { mode } => {
                if !(1..=MAX_MODE).contains(mode) {
                    return Err(Error::Invalid(format!("the mode must be from 1 to {MAX_MODE}, got {mode}")));
                }
            }
        }
        if self.steps.len() > MAX_STEPS {
            return Err(Error::Limit(format!("a requirement names at most {MAX_STEPS} steps")));
        }
        if let Some(name) = self.steps.iter().enumerate().find(|(i, n)| self.steps.iter().take(*i).any(|m| m == *n)).map(|(_, n)| n) {
            return Err(Error::Invalid(format!("step `{}` is listed twice", crate::short(name))));
        }
        for name in &self.steps {
            crate::check_name("step", name)?;
        }
        if self.source.as_ref().is_some_and(|s| s.chars().count() > MAX_SOURCE) {
            return Err(Error::Limit(format!("the source is longer than {MAX_SOURCE} characters")));
        }
        Ok(())
    }
}

impl Model {
    pub fn design_requirements(&self) -> &BTreeMap<String, DesignRequirement> {
        &self.requirements
    }

    pub fn design_requirement(&self, name: &str) -> Option<&DesignRequirement> {
        self.requirements.get(name)
    }

    /// Its set must exist. Its steps need not: a requirement outlives a step that is deleted and
    /// made again, and is not evaluated meanwhile.
    fn check_design_requirement(&self, name: &str, r: &DesignRequirement) -> Result<()> {
        r.validate().map_err(|e| context("requirement", name, e))?;
        match r.quantity.set() {
            Some(set) => require(&self.sets, "set", set).map_err(|e| context("requirement", name, e)),
            None => Ok(()),
        }
    }

    pub fn add_design_requirement(&mut self, name: &str, r: DesignRequirement) -> Result<()> {
        self.check_design_requirement(name, &r)?;
        insert_new(&mut self.requirements, "requirement", name, r)
    }

    pub fn replace_design_requirement(&mut self, name: &str, r: DesignRequirement) -> Result<()> {
        self.check_design_requirement(name, &r)?;
        replace_existing(&mut self.requirements, "requirement", name, r)
    }

    pub fn remove_design_requirement(&mut self, name: &str) -> Result<()> {
        remove_existing(&mut self.requirements, "requirement", name).map(|_| ())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Procedure, Set, Step};

    fn limit(bound: Bound, limit: f64, factor: f64) -> DesignRequirement {
        DesignRequirement { quantity: LimitedQuantity::Frequency { mode: 1 }, bound, limit, factor, steps: Vec::new(), source: None }
    }

    /// Every case of the module's table, just inside, on and just outside the limit; the margin
    /// has the sign of the answer wherever there is one.
    #[test]
    fn the_factor_makes_every_requirement_harder() {
        use Bound::{Max, Min};
        for (bound, l, f, at) in [
            // `at`: the value that just meets it.
            (Max, 10.0, 1.25, 8.0),
            (Max, -10.0, 1.25, -12.5),
            (Min, 10.0, 1.25, 12.5),
            (Min, -10.0, 1.25, -8.0),
        ] {
            let r = limit(bound, l, f);
            let (inside, outside) = match bound {
                Max => (at - 0.5, at + 0.5),
                Min => (at + 0.5, at - 0.5),
            };
            assert_eq!(r.assess(at), Some(Assessment { met: true, margin: Some(0.0) }), "{bound:?} {l}");
            let (a, b) = (r.assess(inside).unwrap(), r.assess(outside).unwrap());
            assert!(a.met && a.margin.unwrap() > 0.0, "{bound:?} {l}: {a:?}");
            assert!(!b.met && b.margin.unwrap() < 0.0, "{bound:?} {l}: {b:?}");
        }
        // NASA-STD-5020B's margin of safety: allowable / (factor × load) − 1.
        assert_eq!(limit(Max, 300.0, 1.5).assess(100.0).unwrap().margin, Some(1.0));
        assert_eq!(limit(Min, 60.0, 1.0).assess(90.0).unwrap().margin, Some(0.5));
    }

    #[test]
    fn where_there_is_no_ratio_there_is_no_margin() {
        use Bound::{Max, Min};
        for (r, v, met) in [
            (limit(Max, 0.0, 2.0), 0.0, true),
            (limit(Max, 0.0, 2.0), 1e-9, false),
            (limit(Min, 0.0, 2.0), -1e-9, false),
            (limit(Max, 10.0, 2.0), 0.0, true),
            (limit(Max, 10.0, 2.0), -400.0, true),
            (limit(Min, -10.0, 2.0), 400.0, true),
        ] {
            assert_eq!(r.assess(v), Some(Assessment { met, margin: None }), "{r:?} at {v}");
        }
        // An infinite safety factor meets a lower limit; an infinite stress no upper one.
        assert_eq!(limit(Min, 1.5, 1.0).assess(f64::INFINITY), Some(Assessment { met: true, margin: Some(f64::INFINITY) }));
        assert_eq!(limit(Max, 1.5, 1.0).assess(f64::INFINITY), Some(Assessment { met: false, margin: Some(-1.0) }));
        assert_eq!(limit(Max, 1.5, 1.0).assess(f64::NAN), None);
    }

    #[test]
    fn a_requirement_follows_renames_and_holds_its_set() {
        let mut m = Model::default();
        m.add_set("tip", Set::of_geometry(vec![crate::GeometryRef::body("Arm").unwrap()])).unwrap();
        m.add_step(Step::new("Lift", Procedure::Static {}), None).unwrap();
        let quantity = LimitedQuantity::Field { field: "displacement".into(), set: Some("tip".into()), take: Take::Max };
        let r = DesignRequirement { quantity, steps: vec!["Lift".into()], source: Some("drawing, note 7".into()), ..limit(Bound::Max, 5e-4, 1.0) };
        m.add_design_requirement("R4", r.clone()).unwrap();
        assert!(m.remove_set("tip").unwrap_err().to_string().contains("requirement `R4`"));
        m.rename(crate::rename::Kind::Set, "tip", "end").unwrap();
        m.rename(crate::rename::Kind::Step, "Lift", "Raise").unwrap();
        m.rename(crate::rename::Kind::Requirement, "R4", "Deflection").unwrap();
        let now = m.design_requirement("Deflection").unwrap();
        assert_eq!((now.quantity.set(), now.steps.as_slice()), (Some("end"), &["Raise".to_string()][..]));
        // A deleted step leaves the requirement, naming it.
        m.remove_step("Raise").unwrap();
        assert_eq!(m.design_requirement("Deflection").unwrap().steps, ["Raise"]);
        let read: Model = serde_json::from_str(&serde_json::to_string(&m).unwrap()).unwrap();
        assert_eq!(read, m);
        assert!(!serde_json::to_string(&Model::default()).unwrap().contains("requirements"));
    }

    #[test]
    fn bad_requirements_are_refused() {
        let mut m = Model::default();
        let field = |field: &str, set: Option<&str>| DesignRequirement {
            quantity: LimitedQuantity::Field { field: field.into(), set: set.map(str::to_string), take: Take::Max },
            ..limit(Bound::Max, 1.0, 1.0)
        };
        for bad in [
            limit(Bound::Max, f64::NAN, 1.0),
            limit(Bound::Max, f64::INFINITY, 1.0),
            limit(Bound::Max, 1.0, 0.0),
            limit(Bound::Max, 1.0, -2.0),
            limit(Bound::Max, 1.0, f64::NAN),
            limit(Bound::Max, 1.0, 1e300),
            DesignRequirement { quantity: LimitedQuantity::Buckling { mode: 0 }, ..limit(Bound::Min, 1.0, 1.0) },
            field("", None),
            field("von mises", None),
            field("von_mises", Some("nope")),
            DesignRequirement { steps: vec!["A".into(), "A".into()], ..limit(Bound::Min, 1.0, 1.0) },
            DesignRequirement { source: Some("x".repeat(MAX_SOURCE + 1)), ..limit(Bound::Min, 1.0, 1.0) },
        ] {
            assert!(m.add_design_requirement("R", bad.clone()).is_err(), "{bad:?}");
        }
        assert!(m.design_requirements().is_empty());
    }

    #[test]
    fn a_reactions_magnitude_does_not_overflow() {
        assert_eq!(ReactionPart::Force.of([3.0, 0.0, 4.0]), 5.0);
        assert_eq!(ReactionPart::Force.of([0.0; 3]), 0.0);
        assert!((ReactionPart::Moment.of([3e200, 0.0, 4e200]) / 5e200 - 1.0).abs() < 1e-15);
        assert_eq!(ReactionPart::Mz.of([1.0, 2.0, -3.0]), -3.0);
    }
}
