//! Load combinations as results: wherever a results command takes a solved step, it takes the
//! name of a combination ([`fieldcraft_model::combinations`]) too.
//!
//! The sum ([`fieldcraft_solver::combine`]) is formed when a command names the combination, from
//! its steps' latest results, and dropped when the command ends unless the display or the path
//! plot shows it: the session and its files keep the steps' results only. It is stale as soon as
//! one of the steps is, and current again when they are.

use std::sync::{Arc, Weak};

use fieldcraft_model::{Combination, Term};
use fieldcraft_solver::{StaticResult, StepResult as Implicit};
use serde_json::Value;

use crate::schema::{Collection, Field, Kind};
use crate::{EngineError, Result, Session, StepResult};

/// A combination's sum, with what it was formed from.
#[derive(Debug, Clone)]
pub(crate) struct Combined {
    terms: Vec<Term>,
    /// The steps' results, in the terms' order: to tell them from later ones, not to keep them.
    parts: Vec<Weak<StepResult>>,
    /// Formed while every part was current, so the model said whether the steps may be added.
    /// One formed from a stale part is only shown as stale.
    checked: bool,
    result: Arc<StepResult>,
}

/// The linear static result a combination may add, or why it may not.
fn addable(r: &StepResult) -> Result<&StaticResult> {
    match r {
        StepResult::Implicit(Implicit::Static(s)) => Ok(s),
        StepResult::Grid(_) => Err(EngineError::Params(format!(
            "step `{}` was solved on a grid, which keeps no mesh nodes: solve it on the mesh (solve.static) to add it",
            r.step()
        ))),
        _ => Err(EngineError::Params(format!("the result of step `{}` is not a linear static one: solve it again", r.step()))),
    }
}

impl Session {
    /// The steps whose results `name` stands for: a combination's, or the step itself.
    pub(crate) fn steps_of<'a>(&'a self, name: &'a str) -> Vec<&'a str> {
        self.model.combination(name).map_or_else(|| vec![name], |c| c.steps().collect())
    }

    /// The latest results of a combination's steps, in the terms' order, and whether all are
    /// current.
    fn combination_parts(&self, combination: &Combination) -> Result<(Vec<(&Arc<StepResult>, &StaticResult)>, bool)> {
        let mut parts = Vec::with_capacity(combination.terms.len());
        let mut current = true;
        for step in combination.steps() {
            let (revision, r) =
                self.results.get(step).ok_or_else(|| EngineError::Params(format!("step `{step}` has no result; solve it first (solve.run)")))?;
            parts.push((r, addable(r)?));
            current &= *revision == self.revision;
        }
        Ok((parts, current))
    }

    /// The sum of combination `name` as last formed ([`Session::combine`]), if it is of the
    /// steps' latest results, and whether it is current.
    pub(crate) fn combined(&self, name: &str) -> Option<(&Arc<StepResult>, bool)> {
        let c = self.combined.get(name)?;
        let combination = self.model.combination(name)?;
        let (parts, current) = self.combination_parts(combination).ok()?;
        c.is_of(combination, &parts).then_some((&c.result, current && c.checked))
    }

    /// Form the sum of combination `name` for [`Session::latest_result`] to hand out, unless it is
    /// there already. The error names the step that cannot be added and the reason.
    pub fn combine(&mut self, name: &str) -> Result<()> {
        let combination = self.model.combination(name).ok_or_else(|| EngineError::Params(format!("no combination `{name}`")))?;
        let of = |e: EngineError| EngineError::context(format!("combination `{name}`"), e);
        let (parts, current) = self.combination_parts(combination).map_err(of)?;
        if self.combined.get(name).is_some_and(|c| c.is_of(combination, &parts) && (c.checked || !current)) {
            return Ok(());
        }
        // The definitions of current results are the ones they were solved from; a stale one's
        // are gone, and its sum is shown as stale.
        if current {
            self.model.superposable(combination).map_err(|e| of(e.into()))?;
        }
        let terms: Vec<(&StaticResult, f64)> = parts.iter().zip(&combination.terms).map(|((_, r), t)| (*r, t.factor)).collect();
        let sum = fieldcraft_solver::combine(name, &terms).map_err(|e| of(e.into()))?;
        let formed = Combined {
            terms: combination.terms.clone(),
            parts: parts.iter().map(|(r, _)| Arc::downgrade(r)).collect(),
            checked: current,
            result: Arc::new(StepResult::Implicit(Implicit::Static(sum))),
        };
        self.combined.insert(name.to_string(), formed);
        Ok(())
    }

    /// Form the combinations the parameters `p` of a command name where its `form` takes a solved
    /// step, so the command finds them like steps.
    pub(crate) fn combine_named(&mut self, form: &[Field], p: &Value) -> Result<()> {
        if self.model.combinations().is_empty() {
            return Ok(());
        }
        for field in form {
            let Some(value) = p.get(field.key) else { continue };
            let names: Vec<&str> = match field.kind {
                Kind::Ref(Collection::SolvedStep) => value.as_str().into_iter().collect(),
                Kind::RefList(Collection::SolvedStep) => value.as_array().into_iter().flatten().filter_map(Value::as_str).collect(),
                _ => continue,
            };
            for name in names {
                if self.model.combination(name).is_some() {
                    self.combine(name)?;
                }
            }
        }
        Ok(())
    }

    /// After a command: only what the display and the path plot show stays, formed anew when its
    /// steps were solved again. The display of a combination that is gone shows the model.
    pub(crate) fn settle_combinations(&mut self) {
        if self.combined.is_empty() && self.model.combinations().is_empty() {
            return;
        }
        if let Some(shown) = self.results_view.as_ref().map(|v| v.step.as_str())
            && self.combined.contains_key(shown)
            && self.model.combination(shown).is_none()
            && !self.results.contains_key(shown)
        {
            self.results_view = None;
        }
        let mut shown: Vec<String> = self.results_view.iter().map(|v| v.step.clone()).chain(self.path_plot.iter().map(|p| p.step.clone())).collect();
        shown.dedup();
        shown.retain(|name| self.model.combination(name).is_some());
        self.combined.retain(|name, _| shown.contains(name));
        for name in shown {
            // One that cannot be formed now shows nothing; a command that names it says why.
            if self.combine(&name).is_err() {
                self.combined.remove(&name);
            }
        }
    }

    /// The names a results command takes for a step: every step with a result, then every
    /// combination whose steps all have one it can add, each with whether it is current.
    pub fn result_names(&self) -> impl Iterator<Item = (&str, bool)> {
        self.result_steps().filter(|(name, _)| self.model.combination(name).is_none()).chain(
            self.model.combinations().iter().filter_map(|(name, c)| self.combination_parts(c).ok().map(|(_, current)| (name.as_str(), current))),
        )
    }

    /// Why the result of `name`, a step or a combination, is stale.
    pub(crate) fn stale_message(&self, name: &str) -> String {
        let stale = |step: &&str| self.results.get(*step).is_some_and(|(revision, _)| *revision != self.revision);
        match self.steps_of(name).into_iter().find(stale) {
            Some(step) if step != name => {
                format!("combination `{name}` is stale (the model changed since its step `{step}` was solved); solve the step again")
            }
            _ => format!("the result of step `{name}` is stale (the model changed since it was solved); solve it again"),
        }
    }
}

impl Combined {
    /// Whether it is the sum `combination` asks for, of the results `parts`.
    fn is_of(&self, combination: &Combination, parts: &[(&Arc<StepResult>, &StaticResult)]) -> bool {
        // One part per term.
        self.terms == combination.terms && self.parts.iter().zip(parts).all(|(a, (b, _))| std::ptr::eq(a.as_ptr(), Arc::as_ptr(b)))
    }
}

#[cfg(test)]
mod tests;
