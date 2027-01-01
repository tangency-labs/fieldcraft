//! Stress-life fatigue of a solved linear static step: its fatigue assessment
//! ([`fieldcraft_model::FatigueAssessment`], `model.fatigue.set`) read at every node with the
//! fatigue data (`model.material.fatigue`) and the strengths (`model.material.strength`) of the
//! materials around it (`fieldcraft_fem::fatigue` holds the method and its sources).
//!
//! Nothing is saved: the fields are computed from the step's saved result and the saved
//! definitions when they are asked for (contours, probes, path plots, `results.fatigue`), so
//! they survive save and open with no change to the results encoding, and follow an edit of the
//! assessment or the materials' fatigue data at once, without solving again. The session keeps the
//! fields it evaluated last, until the model changes ([`Session::field_values`]).
//!
//! At each node the reference stress is the step's nodal stress (averaged over the elements
//! around the node, as the step stores it). A node on the boundary of two materials with fatigue
//! data takes the worse of the two (larger damage, smaller safety factor, which a static failure
//! in either bounds by its strength factor); a node of no element
//! whose material has fatigue data has no value.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, PoisonError, Weak};

use fieldcraft_fem::fatigue::{self as method, Cycle, Properties};
use fieldcraft_model::fatigue::Counting;
use fieldcraft_model::{Fatigue, FatigueAssessment, Loading, Model, SectionKind, Strength};
use fieldcraft_solver::StaticResult;

use crate::results::{Field, Kind, Pick};
use crate::{EngineError, Result, Session, StepResult};

/// The most node-cycle evaluations one assessment makes (nodes times materials times distinct cycles): a cap on
/// the work a hostile history can ask for.
pub const MAX_WORK: usize = 500_000_000;

/// How many node-cycle evaluations pass between two checks for a cancel.
pub(crate) const CHECK_EVERY: usize = 2048;

/// The fatigue at one node.
#[derive(Debug, Clone, PartialEq)]
pub struct NodeFatigue {
    /// The worst of the node's materials.
    pub point: method::Point,
    /// The material that point is of.
    pub material: String,
    /// The reference stress measure (the step's stress, before the load factors).
    pub reference: f64,
    /// The step's von Mises stress times the largest load factor exceeds the yield strength:
    /// the stress is not elastic there, and the stress-life method does not apply.
    pub above_yield: bool,
}

/// A fatigue assessment evaluated over a result.
#[derive(Debug, Clone)]
pub struct Evaluation {
    /// The step's result nodes ([`StepResult::nodes`] order), each with its fatigue or `None`.
    pub nodes: Vec<(u32, Option<NodeFatigue>)>,
    /// The load factor cycles counted, combined (range and mean in load factors).
    pub cycles: Vec<Cycle>,
    /// Whether the loading is one constant amplitude cycle (life in cycles, else in blocks).
    pub constant: bool,
    /// Whether some material in use has an endurance limit (the safety factor is defined).
    pub endurance: bool,
    /// The history is counted once: its damage is of one pass, and there is no life (a block
    /// that repeats is what a life counts).
    pub once: bool,
    /// Every material in use has an ultimate strength, so the peak stress was checked against it
    /// everywhere; otherwise (some or none) the warnings say where no static check was made.
    pub static_check: bool,
    /// What the user should know about where the method may not apply.
    pub warnings: Vec<String>,
}

/// The assessment of `step` in `model`, or why there is none.
pub fn assessment<'a>(model: &'a Model, step: &str) -> Result<&'a FatigueAssessment> {
    model.fatigue(step).ok_or_else(|| EngineError::Params(format!("step `{step}` has no fatigue assessment: define one with model.fatigue.set")))
}

/// The linear static result of `r`, or why fatigue cannot read it.
pub fn linear_static(r: &StepResult) -> Result<&StaticResult> {
    match r.kind() {
        Kind::Static(s) if s.nonlinear.is_none() => Ok(s),
        Kind::Static(s) => Err(EngineError::Params(format!(
            "step `{}` is nonlinear: its stress is not proportional to its load, so its cycles cannot be scaled from it",
            s.step
        ))),
        _ => Err(EngineError::Params(format!("step `{}` is not a linear static step: fatigue reads a linear static stress field", r.step()))),
    }
}

// How many times `inputs` ran on this thread (the tests count the serialisations).
#[cfg(test)]
thread_local!(pub(crate) static INPUTS_CALLS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) });

/// What the fatigue fields of `step` read besides its result, as text to compare: its assessment
/// and the materials' fatigue data and strengths. The first two are no step input (an edit keeps
/// the result current), so a plot of a fatigue field keeps this to tell when it no longer shows
/// them ([`crate::path::Plot::current`]).
pub fn inputs(model: &Model, step: &str) -> String {
    #[cfg(test)]
    INPUTS_CALLS.with(|c| c.set(c.get() + 1));
    let materials: BTreeMap<&str, (Option<&Fatigue>, Option<&Strength>)> =
        model.materials().iter().map(|(name, m)| (name.as_str(), (m.fatigue.as_ref(), m.strength.as_ref()))).collect();
    serde_json::json!({"assessment": model.fatigue(step), "materials": materials}).to_string()
}

/// The load factor cycles of `loading`, combined.
pub fn cycles(loading: &Loading) -> Vec<Cycle> {
    match loading {
        Loading::History { factors, counting: Counting::Repeated } => method::rainflow_repeated(factors),
        Loading::History { factors, counting: Counting::Once } => method::rainflow(factors),
        _ => {
            let (max, min) = loading.constant().unwrap_or((0.0, 0.0));
            method::combine(vec![Cycle { range: max - min, mean: 0.5 * (max + min), count: 1.0 }])
        }
    }
}

// How many times `node_materials` walked the elements on this thread (the tests count the walks).
#[cfg(test)]
thread_local!(pub(crate) static ELEMENT_WALKS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) });

// A test's hook at each cancellation check of `evaluate_within`, with the work done so far.
#[cfg(test)]
thread_local!(pub(crate) static ON_CHECK: std::cell::RefCell<Option<Box<dyn Fn(usize)>>> = const { std::cell::RefCell::new(None) });

/// The materials with fatigue data around each node of `model`'s mesh, by node label (each list
/// sorted and without repeats), and the warnings about the sections they come from.
fn node_materials(model: &Model) -> Result<(BTreeMap<u32, Vec<&str>>, Vec<String>)> {
    #[cfg(test)]
    ELEMENT_WALKS.with(|c| c.set(c.get() + 1));
    let mut out: BTreeMap<u32, BTreeSet<&str>> = BTreeMap::new();
    let mut warnings = Vec::new();
    for (name, section) in model.sections() {
        let Some(material) = model.material(&section.material) else { continue };
        if material.fatigue.is_none() {
            continue;
        }
        match section.kind {
            SectionKind::Shell { .. } => {
                warnings.push(format!("section `{name}` is a shell: its nodal stress is its top surface's, so the other surface is not assessed"))
            }
            SectionKind::Beam { .. } | SectionKind::Rod { .. } => {
                warnings.push(format!("section `{name}` is a beam or truss: its nodes carry no stress tensor, and are not assessed"));
                continue;
            }
            _ => {}
        }
        let set = model.resolve_set(&section.set)?;
        for e in set.elements {
            for n in model.element(e).map(|e| e.nodes.as_slice()).unwrap_or_default() {
                out.entry(*n).or_default().insert(section.material.as_str());
            }
        }
    }
    Ok((out.into_iter().map(|(n, m)| (n, m.into_iter().collect())).collect(), warnings))
}

/// Whether `a` is worse than `b`: a static failure is worse than any fatigue life, whatever the
/// damage summed over the cycles; between two alike, the larger damage.
pub(crate) fn worse(a: &method::Point, b: &method::Point) -> bool {
    (a.static_failure && !b.static_failure) || (a.static_failure == b.static_failure && a.damage > b.damage)
}

/// The fatigue assessment of `r`'s step evaluated at its nodes (all of them, or those at the
/// indices `only` into [`StepResult::nodes`]; the others get `None`).
pub fn evaluate(model: &Model, r: &StepResult, only: Option<&[usize]>) -> Result<Evaluation> {
    evaluate_within(model, r, only, MAX_WORK)
}

/// What decides which fatigue fields a result offers ([`availability`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Availability {
    /// The history is counted once: there is no life field.
    pub once: bool,
    /// Some material in use has an endurance limit: there is a safety factor field.
    pub endurance: bool,
}

/// The materials with fatigue data in the sections that carry stress, read from the sections
/// alone (no element is visited, so the cost does not grow with the mesh); refused as
/// [`evaluate`] refuses a section whose set is not on the model.
fn section_materials(model: &Model) -> Result<BTreeSet<&str>> {
    let mut used = BTreeSet::new();
    for section in model.sections().values() {
        if model.material(&section.material).is_none_or(|m| m.fatigue.is_none())
            || matches!(section.kind, SectionKind::Beam { .. } | SectionKind::Rod { .. })
        {
            continue;
        }
        if !model.sets().contains_key(&section.set) {
            return Err(fieldcraft_model::Error::NotFound(format!("set `{}`", section.set)).into());
        }
        used.insert(section.material.as_str());
    }
    Ok(used)
}

/// Each material in `used` with its S-N data and strengths, refused where `mean_stress` needs a
/// strength it lacks.
fn material_data<'a>(model: &'a Model, used: &BTreeSet<&'a str>, mean_stress: fieldcraft_model::MeanStress) -> Result<BTreeMap<&'a str, Properties>> {
    let data: BTreeMap<&str, Properties> = used
        .iter()
        .filter_map(|name| {
            let m = model.material(name)?;
            Some((*name, Properties { fatigue: m.fatigue.clone()?, strength: m.strength }))
        })
        .collect();
    for (name, f) in &data {
        method::check(f, mean_stress).map_err(|e| EngineError::Params(format!("material `{name}`: {e}: give it with model.material.strength")))?;
    }
    Ok(data)
}

/// Which fatigue fields `r` offers, and the reason there are none: what [`evaluate`] decides before
/// it reads a node, from the assessment, the sections' materials and the result's kind, without
/// visiting an element or a node (a path editor asks on every redraw).
pub fn availability(model: &Model, r: &StepResult) -> Result<Availability> {
    let a = assessment(model, r.step())?;
    let s = linear_static(r)?;
    if s.stress.len() != s.nodes.len() {
        return Err(EngineError::Params(format!("step `{}` kept no nodal stresses to assess", s.step)));
    }
    let used = section_materials(model)?;
    if used.is_empty() {
        return Err(EngineError::Params(NO_DATA.into()));
    }
    let data = material_data(model, &used, a.mean_stress)?;
    let endurance = data.values().any(|f| f.fatigue.endurance_limit.is_some());
    Ok(Availability { once: matches!(a.loading, Loading::History { counting: Counting::Once, .. }), endurance })
}

const NO_DATA: &str = "no section's material has fatigue data: give the material an S-N curve with model.material.fatigue";

/// [`evaluate`] with its work limit given (the tests lower it).
pub(crate) fn evaluate_within(model: &Model, r: &StepResult, only: Option<&[usize]>, limit: usize) -> Result<Evaluation> {
    let a = assessment(model, r.step())?;
    let s = linear_static(r)?;
    if s.stress.len() != s.nodes.len() {
        return Err(EngineError::Params(format!("step `{}` kept no nodal stresses to assess", s.step)));
    }
    let (around, mut warnings) = node_materials(model)?;
    let used: BTreeSet<&str> = around.values().flatten().copied().collect();
    if used.is_empty() {
        return Err(EngineError::Params(NO_DATA.into()));
    }
    // Each material's S-N data with its own strengths (`strength`).
    let data = material_data(model, &used, a.mean_stress)?;
    for (name, f) in &data {
        if f.ultimate().is_none() {
            warnings.push(format!(
                "material `{name}` has no ultimate strength (model.material.strength): no static check of the peak stress was made for it"
            ));
        }
    }
    let static_check = data.values().all(|f| f.ultimate().is_some());
    let cycles = cycles(&a.loading);
    let wanted: Vec<usize> = match only {
        Some(k) => k.to_vec(),
        None => (0..s.nodes.len()).collect(),
    };
    // The work dispatched: every cycle once for each material with data at each node assessed.
    let per_node = |i: usize| -> usize {
        let materials = s.nodes.get(i).and_then(|l| around.get(l)).map_or(0, |m| m.iter().filter(|n| data.contains_key(*n)).count());
        materials.saturating_mul(cycles.len().max(1))
    };
    let work = wanted.iter().fold(0usize, |w, i| w.saturating_add(per_node(*i)));
    if work > limit {
        return Err(EngineError::Params(format!(
            "{} nodes with {} distinct cycles at each of their materials is {work} evaluations, more than {limit}: shorten the history or assess fewer nodes",
            wanted.len(),
            cycles.len()
        )));
    }
    let peak = a.loading.peak();
    let extent = a.loading.extent();
    let mut nodes: Vec<(u32, Option<NodeFatigue>)> = s.nodes.iter().map(|n| (*n, None)).collect();
    let (mut done, mut since) = (0usize, CHECK_EVERY);
    // Cancellation is asked by the work done, as the limit counts it, not by the nodes visited.
    let mut spend = |work: usize, done: &mut usize| -> Result<()> {
        *done = done.saturating_add(work);
        since = since.saturating_add(work);
        if since >= CHECK_EVERY {
            since = 0;
            #[cfg(test)]
            ON_CHECK.with(|h| h.borrow().as_ref().map(|f| f(*done)));
            fieldcraft_model::progress::check()?;
        }
        Ok(())
    };
    for i in wanted {
        let (Some((label, slot)), Some(t)) = (nodes.get_mut(i).map(|(l, v)| (*l, v)), s.stress.get(i)) else { continue };
        let Some(materials) = around.get(&label) else { continue };
        if t.iter().any(|x| !x.is_finite()) {
            continue;
        }
        let (m, tie) = (method::measure(a.measure, t), method::sign_tie(t));
        let vm = fieldcraft_fem::von_mises(t) * peak * a.stress_factor;
        let mut worst: Option<NodeFatigue> = None;
        for name in materials {
            let Some(f) = data.get(name) else { continue };
            spend(cycles.len().max(1), &mut done)?;
            let p = method::assess(f, a.mean_stress, a.stress_factor, (m, tie), &cycles, extent)
                .map_err(|e| EngineError::Params(format!("material `{name}`: {e}")))?;
            let above_yield = f.yield_strength().is_some_and(|y| vm > y);
            let node = NodeFatigue { point: p, material: name.to_string(), reference: m, above_yield };
            worst = Some(match worst {
                Some(w) => {
                    let least = |a: Option<f64>, b: Option<f64>| match (a, b) {
                        (Some(a), Some(b)) => Some(a.min(b)),
                        (a, b) => a.or(b),
                    };
                    let sf = least(w.point.safety_factor, p.safety_factor);
                    let strength = least(w.point.strength_factor, p.strength_factor);
                    let above_yield = w.above_yield || above_yield;
                    let mut keep = if worse(&p, &w.point) { node } else { w };
                    // A static failure in either material bounds the node's safety factor, as it
                    // does a single material's ([`method::Point::safety_factor`]).
                    keep.point.safety_factor = sf.map(|f| strength.map_or(f, |n| f.min(n)));
                    keep.point.strength_factor = strength;
                    keep.above_yield = above_yield;
                    keep
                }
                None => node,
            });
        }
        *slot = worst;
    }
    let endurance = data.values().any(|f| f.fatigue.endurance_limit.is_some());
    let once = matches!(a.loading, Loading::History { counting: Counting::Once, .. });
    Ok(Evaluation { nodes, constant: a.loading.constant().is_some(), cycles, endurance, once, static_check, warnings })
}

/// How many times the damage at every node away from sharp corners the one in a corner must be for
/// the corner to decide the life. A choice: a life half as long again is within what the mesh alone
/// changes, since it follows the stress with a power of about ten (4 % of stress here).
const CORNER_DECIDES: f64 = 1.5;

/// Whether the shortest life, at the node `worst` of `e`, is read in a sharp inner corner
/// ([`fieldcraft_model::corners`]) and only there: some node of its material away from every such
/// corner is assessed, and the damage at `worst`, with its mean stress, is clearly above that at all
/// of those, or it fails at once and none of them does.
pub fn decided_by_a_corner(model: &Model, e: &Evaluation, worst: (u32, &NodeFatigue)) -> bool {
    let corners = model.sharp_corners();
    if !corners.near.contains(&worst.0) {
        return false;
    }
    // The nodes of its material, whichever material governs them.
    let sections = model.sections().values().filter(|section| section.material == worst.1.material);
    let elements = sections.filter_map(|section| model.resolve_set(&section.set).ok()).flat_map(|set| set.elements);
    let alike: BTreeSet<u32> = elements.filter_map(|e| model.element(e)).flat_map(|e| e.nodes.iter().copied()).collect();
    let away = e.nodes.iter().filter(|(label, _)| alike.contains(label) && !corners.near.contains(label));
    let next = away.filter_map(|(_, n)| n.as_ref()).map(|n| &n.point).reduce(|a, b| if worse(b, a) { b } else { a });
    next.is_some_and(|next| decides(&worst.1.point, next))
}

/// Whether the point `here` clearly wears out before `next`, the worst of all others.
pub(crate) fn decides(here: &method::Point, next: &method::Point) -> bool {
    !next.static_failure && (here.static_failure || here.damage > CORNER_DECIDES * next.damage)
}

/// How much the elements around a node may disagree about the stress, relative to it, before a life read there
/// is called one of the mesh. A choice: at the hole of a plate (Heywood's factor; tet4, tet10, hex8 and hex20, 2 to
/// 16 elements along a quarter of it) every life below it was within 1.4 times the right one, and the worst above it 14 times too long.
const MESH_DECIDES: f64 = 0.05;

/// How far the stresses of the elements of `material` around the node `label` are from their nodal averages, on
/// average over the nodes of those elements (von Mises stress of the difference). The exact stress has no steps
/// between elements of one material, so this is the mesh's own doing: the measure of O. C. Zienkiewicz and J. Z. Zhu,
/// *A simple error estimator and adaptive procedure for practical engineering analysis*, Int. J. Numer. Meth. Eng.
/// 24:337-357, 1987, read at one place. `None` where no solid or 2D element of the material meets the node.
fn disagreement(model: &Model, r: &StaticResult, label: u32, material: &str) -> Result<Option<f64>> {
    let mut alike = BTreeSet::new();
    for section in model.sections().values().filter(|section| section.material == material) {
        alike.extend(model.resolve_set(&section.set)?.elements);
    }
    let of_material = || {
        let elements = r.elements.iter().filter(|e| alike.contains(&e.label));
        // A truss's stress lies along it alone, whatever the mesh.
        elements.filter_map(|e| model.element(e.label).filter(|m| m.kind.dimension() > 1).map(|m| (&m.nodes, &e.nodal)))
    };
    let around = || of_material().filter(|(nodes, _)| nodes.contains(&label));
    let mut sums: BTreeMap<u32, ([f64; 6], f64)> = around().flat_map(|(nodes, _)| nodes.iter().map(|n| (*n, ([0.0; 6], 0.0)))).collect();
    for (nodes, stress) in of_material() {
        for (n, t) in nodes.iter().zip(stress) {
            if let Some((sum, count)) = sums.get_mut(n) {
                sum.iter_mut().zip(t).for_each(|(a, b)| *a += b);
                *count += 1.0;
            }
        }
    }
    let (mut total, mut count) = (0.0, 0.0);
    for (n, t) in around().flat_map(|(nodes, stress)| nodes.iter().zip(stress)) {
        let Some((sum, k)) = sums.get(n) else { continue };
        let mut apart = *t;
        apart.iter_mut().zip(sum).for_each(|(a, b)| *a -= b / k);
        total += fieldcraft_fem::von_mises(&apart);
        count += 1.0;
    }
    Ok((count > 0.0).then(|| total / count))
}

/// How far the elements around the node `label` disagree about the stress, relative to the one its fatigue `n` is
/// assessed with, when that makes its life the mesh's more than the part's: in the material that decides the life,
/// or with `every_material` in any with fatigue data, since the least safety factor may be another's.
pub fn decided_by_the_mesh(model: &Model, r: &StaticResult, (label, n): (u32, &NodeFatigue), every_material: bool) -> Result<Option<f64>> {
    let with_data = model.materials().iter().filter(|(name, m)| if every_material { m.fatigue.is_some() } else { **name == n.material });
    let mut most: Option<f64> = None;
    for (name, _) in with_data {
        let relative = disagreement(model, r, label, name)?.map(|d| d / n.reference.abs());
        most = relative.into_iter().chain(most).filter(|x| *x > MESH_DECIDES && x.is_finite()).reduce(f64::max);
    }
    Ok(most)
}

/// Why a history counted once has no life field.
pub const ONCE_HAS_NO_LIFE: &str = "a history counted once has damage (fatigue_damage) but no life: its ranges left at the end are counted as half cycles, so 1/damage is not a number of repeats of the history; use counting `repeated` for a life in blocks";

/// Which fatigue field.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Quantity {
    /// log₁₀ of the life (cycles, or blocks of a history); infinite below the endurance limit.
    LogLife,
    /// Palmgren–Miner damage of one cycle or block.
    Damage,
    /// The safety factor against the endurance limit.
    SafetyFactor,
}

/// The fatigue fields of a result at its nodes ([`StepResult::nodes`] order), from one evaluation: not a number where a
/// node has no fatigue data (or, for the safety factor, no endurance limit).
#[derive(Debug)]
pub(crate) struct Fields {
    log_life: Vec<f64>,
    damage: Vec<f64>,
    safety_factor: Vec<f64>,
    once: bool,
    endurance: bool,
}

impl Fields {
    fn of(model: &Model, r: &StepResult) -> Result<Fields> {
        let e = evaluate(model, r, None)?;
        let values = |f: &dyn Fn(&NodeFatigue) -> f64| e.nodes.iter().map(|(_, v)| v.as_ref().map_or(f64::NAN, f)).collect();
        Ok(Fields {
            log_life: values(&|n| n.point.log10_life()),
            damage: values(&|n| n.point.damage),
            safety_factor: values(&|n| n.point.safety_factor.unwrap_or(f64::NAN)),
            once: e.once,
            endurance: e.endurance,
        })
    }

    fn get(&self, quantity: Quantity) -> Result<&Vec<f64>> {
        match quantity {
            Quantity::LogLife if self.once => Err(EngineError::Params(ONCE_HAS_NO_LIFE.into())),
            Quantity::SafetyFactor if !self.endurance => {
                Err(EngineError::Params("the safety factor needs an endurance limit: no material in use gives one (model.material.fatigue)".into()))
            }
            Quantity::LogLife => Ok(&self.log_life),
            Quantity::Damage => Ok(&self.damage),
            Quantity::SafetyFactor => Ok(&self.safety_factor),
        }
    }
}

/// A fatigue field at every node of `r` ([`StepResult::nodes`] order): not a number where a node
/// has no fatigue data (or, for the safety factor, no endurance limit).
pub fn field(model: &Model, r: &StepResult, quantity: Quantity) -> Result<Vec<f64>> {
    Fields::of(model, r)?.get(quantity).cloned()
}

/// The fatigue fields last evaluated, of which result and in which state of the model.
#[derive(Debug)]
pub(crate) struct Kept {
    revision: u64,
    result: Weak<StepResult>,
    fields: Arc<Fields>,
}

/// [`Kept`], shared by a session and its copies: a job on a copy leaves the fields to the session it came from.
pub(crate) type Shared = Arc<Mutex<Option<Kept>>>;

/// A field of more node-cycle evaluations than this is calculated in the background by the desktop app.
const LONG_WORK: usize = 200_000;

impl Session {
    /// The fields of `r` if they are the ones kept.
    fn kept_fatigue(&self, r: &Arc<StepResult>) -> Option<Arc<Fields>> {
        let kept = self.fatigue_fields.lock().unwrap_or_else(PoisonError::into_inner);
        let kept = kept.as_ref().filter(|k| k.revision == self.revision() && k.result.ptr_eq(&Arc::downgrade(r)))?;
        Some(kept.fields.clone())
    }

    /// A field's value at every node of the result ([`crate::results::field_values`]). The fatigue fields are kept, all
    /// three together, until another result's are evaluated: a redraw does not evaluate them again.
    pub fn field_values(&self, r: &Arc<StepResult>, field: Field, pick: Pick) -> Result<Vec<f64>> {
        let quantity = match field {
            Field::FatigueLogLife => Quantity::LogLife,
            Field::FatigueDamage => Quantity::Damage,
            Field::FatigueSafetyFactor => Quantity::SafetyFactor,
            _ => return crate::results::field_values(&self.model, r, field, pick),
        };
        let fields = match self.kept_fatigue(r) {
            Some(fields) => fields,
            None => {
                let fields = Arc::new(Fields::of(&self.model, r)?);
                let mut kept = self.fatigue_fields.lock().unwrap_or_else(PoisonError::into_inner);
                // Asked with the fields locked: a cancelled job leaves those of the job that replaced it.
                fieldcraft_model::progress::check()?;
                *kept = Some(Kept { revision: self.revision(), result: Arc::downgrade(r), fields: fields.clone() });
                drop(kept);
                fields
            }
        };
        fields.get(quantity).cloned()
    }

    /// Whether the fatigue fields of `step`'s current result are still to be evaluated and take long enough for a
    /// background job. Quick to ask: it bounds the distinct cycles by the history's length.
    pub fn fatigue_takes_long(&self, step: &str) -> bool {
        let Some((r, true)) = self.latest_result(step) else { return false };
        let (Ok(a), Ok(s)) = (assessment(&self.model, step), linear_static(r)) else { return false };
        let points = match &a.loading {
            Loading::History { factors, .. } => factors.len().max(1),
            _ => 1,
        };
        s.nodes.len().saturating_mul(points) > LONG_WORK && self.kept_fatigue(r).is_none()
    }

    /// Whether `results.contour` with `params` would evaluate fatigue fields for long ([`Session::fatigue_takes_long`]).
    pub fn contour_takes_long(&self, params: &serde_json::Value) -> bool {
        params.get("field").and_then(serde_json::Value::as_str).and_then(Field::parse).is_some_and(Field::is_fatigue)
            && crate::cmd::results::step_for(self, params, crate::cmd::results::Want::Any).is_ok_and(|step| self.fatigue_takes_long(&step))
    }

    /// Evaluate the fatigue field the results view shows, if it shows one, so that drawing it does not have to.
    pub fn prepare_contour(&self) -> Result<()> {
        let Some((view, field)) = self.results_view.as_ref().and_then(|v| Some((v, v.contour.filter(|f| f.is_fatigue())?))) else {
            return Ok(());
        };
        match self.latest_result(&view.step) {
            Some((r, true)) => self.field_values(r, field, view.pick()).map(|_| ()),
            _ => Ok(()),
        }
    }
}
