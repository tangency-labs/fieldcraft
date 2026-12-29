//! Reaction targets: the support reaction a hand calculation expects of a static step, written
//! down with its derivation, to check the solve against (the engine's
//! `model.reaction_target.compare`).
//!
//! A target is one signed global component of the force a named support exerts on the model, with
//! where the number comes from and what it assumes. It carries a [`TargetBasis`], a fingerprint
//! of what the step read when the target was written: once the step reads something else the
//! target is not compared until someone says it still holds or revises it. Every change of a target keeps the
//! record it replaces. No solver reads a target, so it is left out of what a step's result
//! depends on ([`Model::step_inputs`]).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::{Error, Model, Procedure, Result, context, finite};

/// The most earlier records a target keeps.
pub const MAX_RECORDS: usize = 100;
/// The longest derivation or list of assumptions, in characters.
pub const MAX_TEXT: usize = 4000;
/// The most definitions a [`TargetBasis`] names.
pub const MAX_PARTS: usize = 1000;
/// The longest fingerprint, in characters.
const MAX_FINGERPRINT: usize = 128;

/// A global force component.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Component {
    X,
    Y,
    Z,
}

impl Component {
    /// Its place in a vector.
    pub fn index(self) -> usize {
        match self {
            Component::X => 0,
            Component::Y => 1,
            Component::Z => 2,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Component::X => "X",
            Component::Y => "Y",
            Component::Z => "Z",
        }
    }
}

/// What a step read when a target was written, as fingerprints: of everything (`inputs`) and of
/// the definitions that can be named when they change (`parts`, such as "load `push`").
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TargetBasis {
    pub inputs: String,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub parts: BTreeMap<String, String>,
}

impl TargetBasis {
    /// What differs in `now`: "load `second` added". Empty when both describe the same inputs.
    pub fn changes(&self, now: &TargetBasis) -> Vec<String> {
        if self.inputs == now.inputs {
            return Vec::new();
        }
        let mut out = Vec::new();
        for (part, was) in &self.parts {
            match now.parts.get(part) {
                None => out.push(format!("{part} removed")),
                Some(is) if is != was => out.push(format!("{part} changed")),
                Some(_) => {}
            }
        }
        out.extend(now.parts.keys().filter(|p| !self.parts.contains_key(*p)).map(|p| format!("{p} added")));
        if out.is_empty() {
            out.push("the mesh, a set, a connection or the step's settings changed".into());
        }
        out
    }
}

/// A target's value and where it comes from: what a revision replaces.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TargetRecord {
    pub step: String,
    /// The support: the set whose reactions are summed.
    pub set: String,
    pub component: Component,
    /// The expected force of the support on the model (N), positive along the positive axis.
    pub expected: f64,
    /// Where the value comes from (a force balance, a reference).
    pub source: String,
    /// What the value assumes; empty when nothing was written.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub assumptions: String,
    /// The largest difference (N) that still agrees; without one the difference is only shown.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tolerance: Option<f64>,
    /// The step already had a result when this was written.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub after_result: bool,
    pub basis: TargetBasis,
    /// The step and the set it was written for, once a rename gave either another name: History runs the command
    /// that wrote it under these.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub written_for: Option<[String; 2]>,
}

impl TargetRecord {
    /// The step and the set it was written for, by the names they had then.
    fn written_for(&self) -> [&str; 2] {
        self.written_for.as_ref().map_or([self.step.as_str(), self.set.as_str()], |[step, set]| [step.as_str(), set.as_str()])
    }

    /// Follow a rename of a step, or of a set.
    pub(crate) fn rename(&mut self, set: bool, from: &str, to: &str) {
        let names = if set { &self.set } else { &self.step };
        if names != from {
            return;
        }
        if self.written_for.is_none() {
            self.written_for = Some([self.step.clone(), self.set.clone()]);
        }
        *(if set { &mut self.set } else { &mut self.step }) = to.to_string();
    }

    /// Whether `other` says the same, whatever the model was when each was written and whatever its step and set were
    /// renamed to since.
    pub fn says_the_same(&self, other: &TargetRecord) -> bool {
        self.written_for() == other.written_for()
            && self.component == other.component
            && self.expected == other.expected
            && self.source == other.source
            && self.assumptions == other.assumptions
            && self.tolerance == other.tolerance
    }

    fn validate(&self) -> Result<()> {
        finite("the expected reaction", self.expected)?;
        if let Some(t) = self.tolerance {
            finite("the tolerance", t)?;
            if t < 0.0 {
                return Err(Error::Invalid(format!("the tolerance must not be below zero, got {t}")));
            }
        }
        if self.source.trim().is_empty() {
            return Err(Error::Invalid("say where the expected value comes from (`source`)".into()));
        }
        for (what, text) in [("source", &self.source), ("assumptions", &self.assumptions)] {
            let n = text.chars().count();
            if n > MAX_TEXT {
                return Err(Error::Limit(format!("`{what}` has {n} characters; at most {MAX_TEXT} are kept")));
            }
        }
        for name in self.written_for.iter().flatten() {
            crate::check_name("a target's first step or set", name)?;
        }
        let b = &self.basis;
        if b.parts.len() > MAX_PARTS || std::iter::once(&b.inputs).chain(b.parts.values()).any(|f| f.len() > MAX_FINGERPRINT) {
            return Err(Error::Invalid("its fingerprint of the model is not one FieldCraft writes".into()));
        }
        Ok(())
    }
}

/// A reaction target: the record that holds now and those it replaced, oldest first.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReactionTarget {
    pub now: TargetRecord,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub previous: Vec<TargetRecord>,
}

impl ReactionTarget {
    /// Its records in the order they were written, the one that holds now last.
    pub fn records(&self) -> impl Iterator<Item = &TargetRecord> {
        self.previous.iter().chain(std::iter::once(&self.now))
    }

    pub(crate) fn records_mut(&mut self) -> impl Iterator<Item = &mut TargetRecord> {
        self.previous.iter_mut().chain(std::iter::once(&mut self.now))
    }
}

impl Model {
    /// The reaction targets, by name.
    pub fn reaction_targets(&self) -> &BTreeMap<String, ReactionTarget> {
        &self.reaction_targets
    }

    /// Write `record` down as reaction target `name`; the record a target of that name had is
    /// kept in its `previous`.
    pub fn record_reaction_target(&mut self, name: &str, record: TargetRecord) -> Result<()> {
        let target = match self.reaction_targets.get(name) {
            Some(old) => ReactionTarget { now: record, previous: old.records().cloned().collect() },
            None => ReactionTarget { now: record, previous: Vec::new() },
        };
        self.insert_reaction_target(name, target)
    }

    pub(crate) fn insert_reaction_target(&mut self, name: &str, target: ReactionTarget) -> Result<()> {
        crate::check_name("reaction target", name)?;
        let named = |e| context("reaction target", name, e);
        if target.previous.len() > MAX_RECORDS {
            return Err(named(Error::Limit(format!("it keeps at most {MAX_RECORDS} earlier records: delete it and start a new one"))));
        }
        for r in target.records() {
            r.validate().map_err(named)?;
        }
        let now = &target.now;
        let step = self.step(&now.step).ok_or_else(|| named(Error::NotFound(format!("step `{}`", now.step))))?;
        if !keeps_reactions(&step.procedure) {
            return Err(named(Error::Invalid(format!(
                "step `{}` is a {} step: a target is for the reactions of a static step",
                now.step,
                step.procedure.name()
            ))));
        }
        if self.set(&now.set).is_none() {
            return Err(named(Error::NotFound(format!("set `{}`", now.set))));
        }
        self.reaction_targets.insert(name.to_string(), target);
        Ok(())
    }

    /// Note what target `name`'s step reads now under other names: a rename changes the
    /// fingerprint and nothing the target rests on.
    pub fn rebase_reaction_target(&mut self, name: &str, basis: TargetBasis) {
        if let Some(t) = self.reaction_targets.get_mut(name) {
            t.now.basis = basis;
        }
    }

    pub fn remove_reaction_target(&mut self, name: &str) -> Result<ReactionTarget> {
        self.reaction_targets.remove(name).ok_or_else(|| Error::NotFound(format!("reaction target `{name}`")))
    }
}

/// Whether a step of this procedure is solved to one static state with reactions.
pub(crate) fn keeps_reactions(p: &Procedure) -> bool {
    matches!(p, Procedure::Static {} | Procedure::NonlinearStatic(_))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Set, Step};

    fn record(expected: f64) -> TargetRecord {
        TargetRecord {
            step: "Load".into(),
            set: "root".into(),
            component: Component::X,
            expected,
            source: "-60 N/mm² × 40 mm²".into(),
            assumptions: String::new(),
            tolerance: Some(1.0),
            after_result: false,
            basis: TargetBasis { inputs: "a".into(), parts: BTreeMap::from([("load `push`".to_string(), "1".to_string())]) },
            written_for: None,
        }
    }

    fn model() -> Model {
        let mut m = Model::default();
        m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_step(Step::new("Load", Procedure::Static {}), None).unwrap();
        m.add_step(Step::new("Modes", Procedure::Frequency { modes: 3, min_hz: None, max_hz: None }), None).unwrap();
        m
    }

    #[test]
    fn a_revision_keeps_the_record_it_replaces_through_a_file() {
        let mut m = model();
        assert!(serde_json::to_value(&m).unwrap().get("reaction_targets").is_none());
        m.record_reaction_target("Rx", record(-2400.0)).unwrap();
        m.record_reaction_target("Rx", record(-4800.0)).unwrap();
        let t = &m.reaction_targets()["Rx"];
        assert_eq!(t.records().map(|r| r.expected).collect::<Vec<_>>(), [-2400.0, -4800.0]);
        let back: Model = serde_json::from_value(serde_json::to_value(&m).unwrap()).unwrap();
        assert_eq!(back, m);
    }

    #[test]
    fn a_target_follows_its_step_and_set() {
        let mut m = model();
        m.record_reaction_target("Rx", record(1.0)).unwrap();
        m.record_reaction_target("Rx", record(2.0)).unwrap();
        m.rename(crate::rename::Kind::Step, "Load", "Service").unwrap();
        m.rename(crate::rename::Kind::Set, "root", "Base").unwrap();
        assert!(m.reaction_targets()["Rx"].records().all(|r| r.step == "Service" && r.set == "Base"));
        // It still says what the command that wrote it said, and nothing else.
        let now = &m.reaction_targets()["Rx"].now;
        assert!(now.says_the_same(&record(2.0)) && !now.says_the_same(&record(1.0)));
        assert!(!now.says_the_same(&TargetRecord { step: "Service".into(), set: "Base".into(), ..record(2.0) }));
        let back: Model = serde_json::from_value(serde_json::to_value(&m).unwrap()).unwrap();
        assert_eq!(back, m);
        // The support stays while a target names it, and the step stays static.
        assert!(m.remove_set("Base").unwrap_err().to_string().contains("reaction target `Rx`"));
        let modes = Step::new("Service", Procedure::Frequency { modes: 3, min_hz: None, max_hz: None });
        assert!(m.replace_step(modes).unwrap_err().to_string().contains("model.reaction_target.delete"));
        m.remove_step("Service").unwrap();
        assert!(m.reaction_targets().is_empty());
        assert!(m.remove_reaction_target("Rx").is_err());
    }

    #[test]
    fn hostile_targets_are_refused() {
        let mut m = model();
        let before = m.clone();
        let bad: [fn(&mut TargetRecord); 9] = [
            |r| r.expected = f64::NAN,
            |r| r.tolerance = Some(-1.0),
            |r| r.tolerance = Some(f64::INFINITY),
            |r| r.source = "  ".into(),
            |r| r.assumptions = "x".repeat(MAX_TEXT + 1),
            |r| r.step = "Nope".into(),
            |r| r.step = "Modes".into(),
            |r| r.set = "Nope".into(),
            |r| r.basis.inputs = "x".repeat(MAX_FINGERPRINT + 1),
        ];
        for change in bad {
            let mut r = record(1.0);
            change(&mut r);
            assert!(m.record_reaction_target("Rx", r).is_err());
        }
        assert!(m.record_reaction_target("", record(1.0)).is_err());
        assert_eq!(m, before);
        for _ in 0..=MAX_RECORDS {
            m.record_reaction_target("Rx", record(1.0)).unwrap();
        }
        assert!(m.record_reaction_target("Rx", record(1.0)).is_err());
    }

    #[test]
    fn changes_are_named() {
        let basis = |inputs: &str, parts: &[(&str, &str)]| TargetBasis {
            inputs: inputs.into(),
            parts: parts.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect(),
        };
        let was = basis("a", &[("load `p`", "1"), ("load `q`", "1")]);
        assert!(was.changes(&was).is_empty());
        assert_eq!(was.changes(&basis("b", &[("load `p`", "2"), ("load `r`", "1")])), ["load `p` changed", "load `q` removed", "load `r` added"]);
        assert!(was.changes(&basis("b", &[("load `p`", "1"), ("load `q`", "1")]))[0].contains("mesh"));
    }
}
