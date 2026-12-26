//! Load combinations: a named sum of linear static steps, each times a factor.
//!
//! In a linear static analysis the displacements, reactions and stresses are proportional to the
//! loads, so the response to several loads acting together is the sum of the responses to each
//! (the principle of superposition: S. P. Timoshenko and J. N. Goodier, *Theory of Elasticity*,
//! 3rd ed., McGraw-Hill, 1970; R. D. Cook, D. S. Malkus, M. E. Plesha and R. J. Witt, *Concepts and
//! Applications of Finite Element Analysis*, 4th ed., Wiley, 2002). The model keeps the terms
//! only: the sum is formed from the steps' results when it is asked for
//! (`fieldcraft_solver::combine`). No solver reads a combination, so it is left out of what a
//! step's result depends on ([`Model::step_inputs`]) and defining one keeps every result current.
//!
//! The sum describes a solution only when the steps share one stiffness matrix:
//! [`Model::superposable`] refuses steps that hold different degrees of freedom, and steps with a
//! part that does not follow the load (an initial stress, a thermal strain), which a factor would
//! scale without the user seeing it.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::bcs::{canonical_sign, snapped};
use crate::{
    BoundaryCondition, CouplingKind, Error, Extent, InitialField, Load, Model, Procedure, Resolved, Result, Step, context, finite, held_on_axis,
    insert_new, remove_existing, short,
};

/// The most steps one combination adds.
pub const MAX_TERMS: usize = 1_000;

/// The largest factor (in magnitude) a term takes: a cap on hostile input.
pub const MAX_FACTOR: f64 = 1e9; // unit-factors: a cap on a load factor, not a conversion

/// The most characters a note holds.
pub const MAX_NOTE: usize = 1_000;

/// One step of a combination and the factor its loads are taken with.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Term {
    pub step: String,
    pub factor: f64,
}

/// A sum of linear static steps, each times its factor.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Combination {
    pub terms: Vec<Term>,
    /// Where the factors come from, for the person reading the model.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub note: String,
}

impl Combination {
    /// The steps it adds, in the order they are added.
    pub fn steps(&self) -> impl Iterator<Item = &str> {
        self.terms.iter().map(|t| t.step.as_str())
    }

    /// Whether it adds step `step`.
    pub fn uses(&self, step: &str) -> bool {
        self.steps().any(|s| s == step)
    }

    pub fn validate(&self) -> Result<()> {
        if self.terms.is_empty() {
            return Err(Error::Invalid("give at least one term, a step and its factor".into()));
        }
        if self.terms.len() > MAX_TERMS {
            return Err(Error::Limit(format!("{} terms; a combination adds at most {MAX_TERMS} steps", self.terms.len())));
        }
        let mut seen = BTreeSet::new();
        for t in &self.terms {
            finite(&format!("the factor of step `{}`", short(&t.step)), t.factor)?;
            if t.factor.abs() > MAX_FACTOR {
                return Err(Error::Invalid(format!("the factor {} of step `{}` is beyond ±{MAX_FACTOR:e}", t.factor, short(&t.step))));
            }
            if !seen.insert(t.step.as_str()) {
                return Err(Error::Invalid(format!("step `{}` is listed twice: give it once, with the sum of its factors", short(&t.step))));
            }
        }
        if self.note.chars().count() > MAX_NOTE || self.note.chars().any(|c| c.is_control() && c != '\n') {
            return Err(Error::Invalid(format!("the note is at most {MAX_NOTE} characters, with no control characters but line breaks")));
        }
        Ok(())
    }
}

/// The words for the global degrees of freedom 1 to 6.
const DOF_WORDS: [&str; 6] = ["along X", "along Y", "along Z", "about X", "about Y", "about Z"];

/// A direction a support holds at a node: a unit vector (as bits, to compare), and whether the
/// support holds the rotations that go with a symmetry plane too.
type Direction = ([u64; 3], bool);

/// Sets of degrees of freedom, as [`crate::Dofs::bits`] writes them: bit i is degree of freedom
/// i + 1. Along X, Y and Z.
const TRANSLATIONS: u8 = 0b000_111;
/// About X, Y and Z.
const ROTATIONS: u8 = 0b111_000;
/// All six.
const ALL_DOFS: u8 = TRANSLATIONS | ROTATIONS;
/// Those in the plane of a 2D model: along X and Y, and about Z.
const IN_PLANE: u8 = 0b100_011;
/// Those of an axisymmetric model with twist: also the circumferential displacement along Z.
const IN_PLANE_WITH_TWIST: u8 = IN_PLANE | 0b000_100;
/// The relative motion of the bounding planes of generalized plane strain: along Z, about X and Y.
const BOUNDING_PLANES: u8 = 0b011_100;

/// What a step's boundary conditions hold, without the values they give: the global degrees of
/// freedom by node (bit i is degree of freedom i + 1) and the directions inclined to the axes
/// (symmetry planes, frictionless and cylindrical supports).
#[derive(Default)]
struct Held {
    dofs: BTreeMap<u32, u8>,
    directions: BTreeMap<u32, BTreeSet<Direction>>,
}

/// Whether the results of `step` are proportional to its loads, so that they add.
fn is_linear_static(step: &Step) -> bool {
    matches!(step.procedure, Procedure::Static {})
}

impl Held {
    /// Hold those of the global degrees of freedom `mask` that `node` has (`exists`).
    fn dofs(&mut self, node: u32, mask: u8, exists: u8) {
        if mask & exists != 0 {
            *self.dofs.entry(node).or_default() |= mask & exists;
        }
    }

    /// Hold the translation of `node` along the unit vector `n`: a global degree of freedom when
    /// `n` lies along an axis, however the support gives it. `rotates`: the rotations about the
    /// other two directions are held too.
    fn direction(&mut self, node: u32, n: [f64; 3], rotates: bool, exists: u8) {
        let n = snapped(n);
        match n.iter().position(|c| *c != 0.0) {
            Some(k) if !rotates && n.iter().skip(k + 1).all(|c| *c == 0.0) => self.dofs(node, 1 << k, exists),
            _ => {
                // `n` and `-n` hold the same motion: one of the two for both. Adding zero makes a
                // negative zero a positive one.
                let sign = canonical_sign(n);
                self.directions.entry(node).or_default().insert((n.map(|c| (sign * c + 0.0).to_bits()), rotates));
            }
        }
    }
}

impl Model {
    /// The combinations, by name.
    pub fn combinations(&self) -> &BTreeMap<String, Combination> {
        &self.combinations
    }

    pub fn combination(&self, name: &str) -> Option<&Combination> {
        self.combinations.get(name)
    }

    /// Add a combination of linear static steps. Steps and combinations share their names, since
    /// results are asked for by either. Whether the steps can be added is
    /// [`Model::superposable`]'s to say: it depends on the mesh and the supports, which may change.
    pub fn add_combination(&mut self, name: &str, combination: Combination) -> Result<()> {
        if self.step(name).is_some() {
            return Err(Error::Invalid(format!("combination `{name}`: a step has this name, and results are asked for by either; choose another")));
        }
        combination.validate().map_err(|e| context("combination", name, e))?;
        for step in combination.steps() {
            self.linear_static(step).map_err(|e| context("combination", name, e))?;
        }
        insert_new(&mut self.combinations, "combination", name, combination)
    }

    pub fn remove_combination(&mut self, name: &str) -> Result<Combination> {
        remove_existing(&mut self.combinations, "combination", name)
    }

    /// Refuse `name` for a step when a combination has it: results are asked for by either.
    pub(crate) fn not_a_combination(&self, name: &str) -> Result<()> {
        if self.combinations.contains_key(name) {
            return Err(Error::Invalid(format!("step `{name}`: a combination has this name, and results are asked for by either; choose another")));
        }
        Ok(())
    }

    /// The combinations that add step `step`, in words.
    pub(crate) fn combination_users(&self, step: &str) -> impl Iterator<Item = String> {
        self.combinations.iter().filter(move |(_, c)| c.uses(step)).map(|(n, _)| format!("combination `{n}`"))
    }

    /// The steps a combination may add, in the model's order.
    pub fn linear_static_steps(&self) -> impl Iterator<Item = &Step> {
        self.steps().iter().filter(|s| is_linear_static(s))
    }

    /// Step `name`, which must be a linear static one.
    fn linear_static(&self, name: &str) -> Result<&Step> {
        let step = self.step(name).ok_or_else(|| Error::NotFound(format!("step `{}`", short(name))))?;
        if !is_linear_static(step) {
            return Err(Error::Invalid(format!(
                "step `{name}` is a {} step: only linear static steps are added (their results are proportional to their loads)",
                step.procedure.name()
            )));
        }
        Ok(step)
    }

    /// Whether the steps of `combination` can be added as the model stands: linear static steps
    /// without an initial stress or a thermal strain that hold the same degrees of freedom. The
    /// error names the step and the reason. Prescribed displacements may differ between the
    /// steps: they are loads like the others, taken with the step's factor.
    pub fn superposable(&self, combination: &Combination) -> Result<()> {
        self.superposable_on(combination, || Cow::Owned(self.resolve_supports(combination)))
    }

    /// [`Model::superposable`] with the resolved sets at hand, asked for only when the steps have
    /// different boundary conditions.
    pub(crate) fn superposable_on<'r>(&self, combination: &Combination, resolved: impl FnOnce() -> Cow<'r, Resolved>) -> Result<()> {
        if let Some(contact) = self.contacts.keys().next() {
            return Err(Error::Invalid(format!(
                "contact `{contact}` acts in every step, and what it transmits is not proportional to the load: a model with contacts has no linear static results to add"
            )));
        }
        let mut steps = Vec::with_capacity(combination.terms.len());
        for name in combination.steps() {
            let step = self.linear_static(name)?;
            if let Some(load) = step.loads.iter().find(|l| self.load(l).is_some_and(Load::is_temperature)) {
                return Err(Error::Invalid(format!(
                    "step `{name}` has a thermal strain (load `{load}`): not supported yet in a combination, whose factor would scale it"
                )));
            }
            if let Some((field, _)) = self.initial_fields.iter().find(|(_, f)| matches!(f, InitialField::Stress { .. })) {
                return Err(Error::Invalid(format!(
                    "step `{name}` starts from an initial stress (initial field `{field}`): not supported yet in a combination, whose factor would scale it"
                )));
            }
            steps.push(step);
        }
        // Steps with the same boundary conditions hold the same: nothing to compare on the mesh.
        let Some((first, others)) = steps.split_first() else { return Ok(()) };
        if others.iter().all(|s| s.boundary_conditions == first.boundary_conditions) {
            return Ok(());
        }
        let resolved = resolved();
        let rotating = self.rotational_nodes(|l| resolved.planar.contains_key(&l));
        let reference = self.held(first, &resolved, &rotating)?;
        for step in others.iter().filter(|s| s.boundary_conditions != first.boundary_conditions) {
            let held = self.held(step, &resolved, &rotating)?;
            if let Some(why) = held_apart(&resolved, (&first.name, &reference), (&step.name, &held)) {
                return Err(Error::Invalid(format!(
                    "steps `{}` and `{}` hold different degrees of freedom ({why}): the sum of their results solves neither support",
                    first.name, step.name
                )));
            }
        }
        Ok(())
    }

    /// What [`Model::held`] reads of the model resolved against its mesh: the sets the steps of
    /// `combination` hold and those of the 2D sections.
    fn resolve_supports(&self, combination: &Combination) -> Resolved {
        let supports = combination.steps().filter_map(|s| self.step(s)).flat_map(|s| &s.boundary_conditions);
        let supported = supports.filter_map(|name| self.boundary_conditions.get(name)?.target().set());
        let planar = self.sections.values().filter(|s| s.kind.extent().is_some()).map(|s| s.set.as_str());
        let names: BTreeSet<&str> = supported.chain(planar).collect();
        let sets = names.into_iter().filter_map(|name| Some((name.to_string(), self.resolve_set_partial(name)?))).collect();
        Resolved {
            planar: self.planar_elements(&sets),
            twist: self.sections.values().any(|s| s.kind.twist()),
            reference_point_nodes: self.reference_point_nodes(),
            sets,
            ..Resolved::default()
        }
    }

    /// The degrees of freedom of reference point `name` that a step can hold: those that
    /// something acts on (`fieldcraft_solver::constraints`), since a condition on another one
    /// holds nothing. `model` are the ones a point of the model has: all six, or those in the plane
    /// of a 2D model. A generalized plane strain section adds the relative motion of its bounding
    /// planes: along Z, about X and about Y ([`crate::Section::reference_point`]).
    fn point_dofs(&self, name: &str, model: u8) -> u8 {
        let coupled = self.couplings.values().filter(|c| c.reference_point == name).map(|c| match c.kind {
            // A translation of the coupled nodes takes the point's rotations along.
            CouplingKind::Kinematic if c.dofs.bits() & TRANSLATIONS != 0 => c.dofs.bits() | ROTATIONS,
            _ => c.dofs.bits(),
        });
        let discrete = if self.discrete_users(|t| t.reference_point() == Some(name)).is_empty() { 0 } else { ALL_DOFS };
        let slice = if self.sections.values().any(|s| s.reference_point.as_deref() == Some(name)) { BOUNDING_PLANES } else { 0 };
        coupled.fold(discrete, |all, dofs| all | dofs) & model | slice
    }

    /// What step `step` holds on the mesh as it is. The degrees of freedom a node does not have
    /// are left out: rotations where no shell or beam ends (`rotating`), motion out of the plane
    /// of a 2D model, and those of a reference point that nothing acts on. So are those the solver
    /// holds in every step, with a support or without: on the axis of an axisymmetric model
    /// ([`held_on_axis`]).
    fn held(&self, step: &Step, resolved: &Resolved, rotating: &BTreeSet<u32>) -> Result<Held> {
        let in_plane: u8 = match (resolved.is_planar(), resolved.twist) {
            (false, _) => ALL_DOFS,
            (true, false) => IN_PLANE,
            (true, true) => IN_PLANE_WITH_TWIST,
        };
        let axisymmetric = resolved.extent() == Some(Extent::Revolved);
        let always_held = |node: u32| match self.node(node) {
            Some(n) if axisymmetric => held_on_axis(n.xyz, resolved.twist).iter().fold(0u8, |all, (axis, _)| all | (1u8 << axis)),
            _ => 0,
        };
        let mut held = Held::default();
        for name in &step.boundary_conditions {
            let Some(bc) = self.boundary_conditions.get(name) else { continue };
            let point = bc.target().reference_point().map(|name| self.point_dofs(name, in_plane));
            let exists = |node: u32| {
                let node_dofs = if rotating.contains(&node) { in_plane } else { in_plane & TRANSLATIONS };
                point.unwrap_or(node_dofs & !always_held(node))
            };
            for &node in resolved.target_nodes(bc.target()) {
                held.dofs(node, bc.dofs().bits(), exists(node));
            }
            if let BoundaryCondition::Symmetry { target, plane } = bc
                && let Some(n) = plane.inclined()
            {
                for &node in resolved.target_nodes(target) {
                    let exists = exists(node);
                    if exists != 0 {
                        held.direction(node, n, exists & ROTATIONS != 0, exists);
                    }
                }
            }
            for d in bc.held_directions(self, resolved).map_err(|e| context("boundary condition", name, e))?.held {
                held.direction(d.node, d.direction, false, exists(d.node));
            }
        }
        Ok(held)
    }
}

/// The first place where two steps, each with its name, hold different motion, in words; `None`
/// when they hold the same.
fn held_apart(resolved: &Resolved, a: (&str, &Held), b: (&str, &Held)) -> Option<String> {
    let place = |node: u32| match resolved.reference_point_nodes.iter().find(|(_, label)| **label == node) {
        Some((name, _)) => format!("reference point `{name}`"),
        None => format!("node {node}"),
    };
    let nodes: BTreeSet<u32> = a.1.dofs.keys().chain(b.1.dofs.keys()).copied().collect();
    for node in nodes {
        let (x, y) = (a.1.dofs.get(&node).copied().unwrap_or(0), b.1.dofs.get(&node).copied().unwrap_or(0));
        if let Some((bit, word)) = (0u8..).zip(DOF_WORDS).find(|(bit, _)| ((x ^ y) >> bit) & 1 != 0) {
            let (with, without) = if (x >> bit) & 1 != 0 { (a.0, b.0) } else { (b.0, a.0) };
            return Some(format!("{} is held {word} in `{with}`, not in `{without}`", place(node)));
        }
    }
    let nodes: BTreeSet<u32> = a.1.directions.keys().chain(b.1.directions.keys()).copied().collect();
    nodes.into_iter().find(|n| a.1.directions.get(n) != b.1.directions.get(n)).map(|n| {
        format!(
            "{} is held along other directions in `{}` than in `{}` (an inclined symmetry plane, a frictionless or a cylindrical support)",
            place(n),
            b.0,
            a.0
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ElementKind, NonlinearStatic, Section, Set, Symmetry, Target};
    use serde_json::json;

    fn combination(terms: &[(&str, f64)]) -> Combination {
        Combination { terms: terms.iter().map(|(s, f)| Term { step: (*s).into(), factor: *f }).collect(), note: String::new() }
    }

    /// One hex8 with a set at its base (`base`), one at a corner (`corner`), and the static steps
    /// `A` and `B`, each with the boundary conditions named after it.
    fn model(a: BoundaryCondition, b: BoundaryCondition) -> Model {
        let mut m = Model::default();
        for (i, xyz) in
            [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]].iter().enumerate()
        {
            m.set_node(i as u32 + 1, *xyz).unwrap();
        }
        m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
        m.add_set("base", Set { nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
        m.add_set("corner", Set { nodes: vec![1], ..Set::default() }).unwrap();
        for (step, bc) in [("A", a), ("B", b)] {
            let name = format!("hold{step}");
            m.add_boundary_condition(&name, bc).unwrap();
            let mut s = Step::new(step, Procedure::Static {});
            s.boundary_conditions.insert(name);
            m.add_step(s, None).unwrap();
        }
        m
    }

    fn base() -> Target {
        Target::Set("base".into())
    }

    fn fixed() -> BoundaryCondition {
        BoundaryCondition::Fixed { target: base() }
    }

    #[test]
    fn a_combination_round_trips_and_a_model_without_one_writes_nothing_new() {
        let mut m = model(fixed(), fixed());
        assert!(serde_json::to_value(&m).unwrap().get("combinations").is_none());
        let mut c = combination(&[("A", 1.35), ("B", -1.5)]);
        c.note = "factors from the project's load list".into();
        m.add_combination("Lift", c.clone()).unwrap();
        m.superposable(&c).unwrap();
        let saved = serde_json::to_value(&m).unwrap();
        assert_eq!(
            saved["combinations"]["Lift"],
            json!({"terms": [{"step": "A", "factor": 1.35}, {"step": "B", "factor": -1.5}], "note": "factors from the project's load list"})
        );
        assert_eq!(serde_json::from_value::<Model>(saved).unwrap(), m);
        assert_eq!(m.without_mesh().combinations(), m.combinations());
        assert!(m.definition_counts().contains(&("combinations", 1)));
        // It is no input of a step.
        let before = serde_json::to_string(&m.step_inputs("A").unwrap()).unwrap();
        m.remove_combination("Lift").unwrap();
        assert_eq!(serde_json::to_string(&m.step_inputs("A").unwrap()).unwrap(), before);
        assert!(m.remove_combination("Lift").is_err());
    }

    #[test]
    fn steps_and_combinations_share_their_names() {
        let mut m = model(fixed(), fixed());
        let e = m.add_combination("A", combination(&[("B", 1.0)])).unwrap_err().to_string();
        assert!(e.contains("`A`") && e.contains("a step has this name"), "{e}");
        m.add_combination("Both", combination(&[("A", 1.0), ("B", 1.0)])).unwrap();
        assert!(m.add_combination("Both", combination(&[("A", 1.0)])).is_err());
        let before = m.clone();
        for e in
            [m.add_step(Step::new("Both", Procedure::Static {}), None).unwrap_err(), m.rename(crate::rename::Kind::Step, "A", "Both").unwrap_err()]
        {
            assert!(e.to_string().contains("combination") && e.to_string().contains("`Both`"), "{e}");
        }
        assert_eq!(m, before);
        // Names keep the rule of every definition; the note takes free text.
        let e = m.add_combination("Lift, side wind", combination(&[("A", 1.0)])).unwrap_err().to_string();
        assert!(e.contains("try `Lift__side_wind`"), "{e}");
    }

    #[test]
    fn a_step_in_use_is_renamed_along_and_kept() {
        let mut m = model(fixed(), fixed());
        m.add_combination("Both", combination(&[("A", 1.0), ("B", 2.0)])).unwrap();
        m.rename(crate::rename::Kind::Step, "A", "Weight").unwrap();
        assert_eq!(m.combination("Both"), Some(&combination(&[("Weight", 1.0), ("B", 2.0)])));
        let before = m.clone();
        let e = m.remove_step("Weight").unwrap_err();
        assert!(matches!(e, Error::InUse(_)) && e.to_string().contains("combination `Both`"), "{e}");
        // A step that is no longer linear static would leave a file that cannot be opened again.
        let e = m.replace_step(Step::new("B", Procedure::NonlinearStatic(NonlinearStatic::default()))).unwrap_err().to_string();
        assert!(e.contains("combination `Both`") && e.contains("model.combination.delete"), "{e}");
        assert_eq!(m, before);
        m.remove_combination("Both").unwrap();
        m.remove_step("Weight").unwrap();
    }

    #[test]
    fn hostile_combinations_are_refused() {
        let mut m = model(fixed(), fixed());
        m.add_step(Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None }), None).unwrap();
        m.add_step(Step::new("Large", Procedure::NonlinearStatic(NonlinearStatic::default())), None).unwrap();
        let before = m.clone();
        for (terms, why) in [
            (vec![], "at least one term"),
            (vec![("A", 1.0), ("Nope", 1.0)], "step `Nope`"),
            (vec![("A", 1.0), ("Modes", 1.0)], "only linear static"),
            (vec![("Large", 1.0)], "only linear static"),
            (vec![("A", f64::NAN)], "finite"),
            (vec![("A", f64::INFINITY)], "finite"),
            (vec![("A", 1e10)], "beyond"),
            (vec![("A", 1.0), ("A", 2.0)], "listed twice"),
            (vec![("A", 1.0); MAX_TERMS + 1], "at most"),
        ] {
            let e = m.add_combination("C", combination(&terms)).unwrap_err().to_string();
            assert!(e.contains("combination `C`") && e.contains(why), "{e}");
        }
        for note in ["x".repeat(MAX_NOTE + 1), "bell \u{7}".into()] {
            assert!(m.add_combination("C", Combination { note, ..combination(&[("A", 1.0)]) }).is_err());
        }
        for name in ["", "1st", "a b", &"n".repeat(200)] {
            assert!(m.add_combination(name, combination(&[("A", 1.0)])).is_err(), "{name}");
        }
        for bad in [json!({"terms": [{"step": "A"}]}), json!({"terms": [{"step": "A", "factor": 1, "sign": -1}]}), json!({"note": "none"})] {
            assert!(serde_json::from_value::<Combination>(bad.clone()).is_err(), "{bad}");
        }
        assert_eq!(m, before, "refusals change nothing");
    }

    #[test]
    fn the_steps_must_hold_the_same_degrees_of_freedom() {
        let both = combination(&[("A", 1.0), ("B", 1.0)]);
        let held = |values: [Option<f64>; 6]| BoundaryCondition::Displacement { target: base(), values };
        let zero = Some(0.0);
        let x = |plane| BoundaryCondition::Symmetry { target: base(), plane };
        let leaning = |n| x(Symmetry::Normal(n));
        let cylinder = |radial, axial| BoundaryCondition::Cylindrical {
            target: base(),
            origin: [0.5, 0.5, 0.0],
            axis: [0.0, 0.0, 1.0],
            radial,
            axial,
            tangential: None,
        };
        // The same motion held under another name, with another value or from the other side; a
        // solid node has no rotations to hold.
        for (a, b) in [
            (fixed(), held([zero, zero, zero, None, None, None])),
            (held([zero, None, None, None, None, None]), held([Some(1e-3), None, None, None, None, None])),
            (x(Symmetry::X), held([zero, None, None, None, None, None])),
            (leaning([1.0, 1.0, 0.0]), leaning([-1.0, -1.0, 0.0])),
            (cylinder(zero, zero), cylinder(Some(1e-3), zero)),
        ] {
            model(a.clone(), b.clone()).superposable(&both).unwrap_or_else(|e| panic!("{a:?} and {b:?}: {e}"));
        }
        for (a, b, why) in [
            (fixed(), held([zero, zero, None, None, None, None]), "node 1 is held along Z in `A`, not in `B`"),
            (BoundaryCondition::Fixed { target: Target::Set("corner".into()) }, fixed(), "node 2 is held along X in `B`, not in `A`"),
            (leaning([1.0, 1.0, 0.0]), leaning([1.0, 2.0, 0.0]), "node 1 is held along other directions"),
            (cylinder(zero, zero), cylinder(zero, None), "node 1 is held along Z in `A`, not in `B`"),
        ] {
            let e = model(a, b).superposable(&both).unwrap_err().to_string();
            assert!(e.contains("steps `A` and `B` hold different degrees of freedom") && e.contains(why), "{e}");
        }
    }

    /// On shells the rotations are held too, and in a 2D model nothing moves out of the plane.
    #[test]
    fn only_the_degrees_of_freedom_a_node_has_count() {
        let both = combination(&[("A", 1.0), ("B", 1.0)]);
        let held = |values| BoundaryCondition::Displacement { target: base(), values };
        let zero = Some(0.0);
        let sheet = |b: BoundaryCondition, kind| {
            let mut m = model(fixed(), b);
            m.remove_element(1).unwrap();
            m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
            m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
            m.add_material("Steel", crate::Material { density: Some(7850.0), ..Default::default() }).unwrap();
            m.add_section("S", serde_json::from_value::<Section>(json!({"set": "all", "material": "Steel", "kind": kind})).unwrap()).unwrap();
            m
        };
        let shell = json!({"type": "shell", "thickness": 0.1});
        let e = sheet(held([zero, zero, zero, None, None, None]), shell.clone()).superposable(&both).unwrap_err().to_string();
        assert!(e.contains("node 1 is held about X in `A`, not in `B`"), "{e}");
        sheet(held([zero; 6]), shell).superposable(&both).unwrap();
        let plane = json!({"type": "plane_stress", "thickness": 0.1});
        sheet(held([zero, zero, None, None, None, None]), plane.clone()).superposable(&both).unwrap();
        // A frictionless support of a 2D model holds the normals of its set's edges.
        let smooth = |kind| {
            let mut m = sheet(fixed(), kind);
            m.add_set("side", Set { edges: vec![crate::ElementEdge { element: 1, edge: 1 }], ..Set::default() }).unwrap();
            m.add_boundary_condition("slide", BoundaryCondition::Frictionless { target: Target::Set("side".into()) }).unwrap();
            for (bc, on) in [("holdA", false), ("slide", true)] {
                m.set_boundary_condition_active("A", bc, on).unwrap();
            }
            m
        };
        let mut m = smooth(plane);
        let e = m.superposable(&both).unwrap_err().to_string();
        assert!(e.contains("node 1 is held along X in `B`, not in `A`"), "{e}");
        // The same face held under two names.
        m.add_boundary_condition("again", BoundaryCondition::Frictionless { target: Target::Set("side".into()) }).unwrap();
        for (bc, on) in [("holdB", false), ("again", true)] {
            m.set_boundary_condition_active("B", bc, on).unwrap();
        }
        m.superposable(&both).unwrap();
    }

    /// A support along a global axis is the same support however it is given; an inclined one is
    /// not.
    #[test]
    fn a_direction_along_an_axis_is_the_global_degree_of_freedom() {
        let both = combination(&[("A", 1.0), ("B", 1.0)]);
        let held = |values: [Option<f64>; 6]| BoundaryCondition::Displacement { target: base(), values };
        let zero = Some(0.0);
        let along =
            |axis, radial| BoundaryCondition::Cylindrical { target: base(), origin: [0.5, -1.0, 0.0], axis, radial, axial: zero, tangential: None };
        let x = held([zero, None, None, None, None, None]);
        for (a, b) in [
            (along([1.0, 0.0, 0.0], None), x.clone()),
            (x.clone(), along([-3.0, 0.0, 0.0], None)),
            // In the plane z = 0 of the axis the radial direction is Y at every node.
            (along([1.0, 0.0, 0.0], zero), held([Some(1e-3), zero, None, None, None, None])),
        ] {
            model(a.clone(), b.clone()).superposable(&both).unwrap_or_else(|e| panic!("{a:?} and {b:?}: {e}"));
        }
        for (a, why) in [
            (along([0.0, 1.0, 0.0], None), "node 1 is held along X in `B`, not in `A`"),
            (along([1.0, 0.0, 0.0], zero), "node 1 is held along Y in `A`, not in `B`"),
            (along([1.0, 1e-6, 0.0], None), "node 1 is held along X in `B`, not in `A`"),
        ] {
            let e = model(a, x.clone()).superposable(&both).unwrap_err().to_string();
            assert!(e.contains(why), "{e}");
        }
    }

    /// The solver holds a node on the axis of an axisymmetric model radially, and around the axis
    /// with twist, in every step: a support that holds the same there makes no difference. Every
    /// other one does.
    #[test]
    fn a_support_on_the_axis_holds_what_symmetry_holds() {
        let both = combination(&[("A", 1.0), ("B", 1.0)]);
        let zero = Some(0.0);
        // Node 1 is on the axis at x = 0, or off it by `inner`; `base` adds node 2 at x = 1.
        let disc = |kind: &serde_json::Value, inner: f64, set: &str, a: [Option<f64>; 3], b: [Option<f64>; 3]| {
            let held = |v: [Option<f64>; 3]| BoundaryCondition::Displacement {
                target: Target::Set(set.into()),
                values: [v[0], v[1], v[2], None, None, None],
            };
            let mut m = model(held(a), held(b));
            m.set_node(1, [inner, 0.0, 0.0]).unwrap();
            m.remove_element(1).unwrap();
            m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
            m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
            m.add_material("Steel", crate::Material { density: Some(7850.0), ..Default::default() }).unwrap();
            m.add_section("S", serde_json::from_value::<Section>(json!({"set": "all", "material": "Steel", "kind": kind})).unwrap()).unwrap();
            m.superposable(&both).map_err(|e| e.to_string())
        };
        let plain = json!({"type": "axisymmetric"});
        let twisted = json!({"type": "axisymmetric", "twist": true});
        let strain = json!({"type": "plane_strain", "thickness": 1.0});
        let (y, xy, yz) = ([None, zero, None], [zero, zero, None], [None, zero, zero]);
        for (kind, a, b) in [(&plain, y, xy), (&plain, xy, y), (&twisted, y, xy), (&twisted, y, yz), (&twisted, xy, yz)] {
            disc(kind, 0.0, "corner", a, b).unwrap_or_else(|e| panic!("{kind} {a:?} and {b:?}: {e}"));
        }
        for (kind, inner, set, a, b, why) in [
            // At a node off the axis, however close.
            (&plain, 0.0, "base", y, xy, "node 2 is held along X in `B`, not in `A`"),
            (&twisted, 0.0, "base", yz, y, "node 2 is held along Z in `A`, not in `B`"),
            (&plain, 1e-9, "corner", y, xy, "node 1 is held along X in `B`, not in `A`"),
            // Along the axis, and in a model that is not axisymmetric.
            (&plain, 0.0, "corner", [zero, None, None], xy, "node 1 is held along Y in `B`, not in `A`"),
            (&strain, 0.0, "corner", y, xy, "node 1 is held along X in `B`, not in `A`"),
        ] {
            let e = disc(kind, inner, set, a, b).unwrap_err();
            assert!(e.contains(why), "{kind} {set}: {e}");
        }
    }

    /// The reference point of a generalized plane strain section moves along Z and turns about X
    /// and Y (`fieldcraft_fem::plane::GENERALIZED_KINDS`), out of the plane of its 2D model.
    #[test]
    fn a_generalized_plane_strain_point_holds_its_bounding_planes() {
        let both = combination(&[("A", 1.0), ("B", 1.0)]);
        let zero = Some(0.0);
        let slab = |a: [Option<f64>; 6], b: [Option<f64>; 6]| {
            let mut m = model(fixed(), fixed());
            m.remove_element(1).unwrap();
            m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
            m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
            m.add_material("Steel", crate::Material { density: Some(7850.0), ..Default::default() }).unwrap();
            m.add_reference_point("RP", crate::ReferencePoint { xyz: [0.5, 0.5, 0.0], label: 50 }).unwrap();
            let section = json!({"set": "all", "material": "Steel", "kind": {"type": "generalized_plane_strain"}, "reference_point": "RP"});
            m.add_section("S", serde_json::from_value::<Section>(section).unwrap()).unwrap();
            for (step, values) in [("A", a), ("B", b)] {
                let name = format!("planes{step}");
                m.add_boundary_condition(&name, BoundaryCondition::Displacement { target: Target::ReferencePoint("RP".into()), values }).unwrap();
                m.set_boundary_condition_active(step, &name, true).unwrap();
            }
            m
        };
        let held = [None, None, zero, zero, zero, None];
        for (k, word) in [(2, "along Z"), (3, "about X"), (4, "about Y")] {
            let mut free = held;
            free[k] = None;
            let e = slab(held, free).superposable(&both).unwrap_err().to_string();
            assert!(e.contains(&format!("reference point `RP` is held {word} in `A`, not in `B`")), "{e}");
            let e = slab(free, held).superposable(&both).unwrap_err().to_string();
            assert!(e.contains(&format!("reference point `RP` is held {word} in `B`, not in `A`")), "{e}");
        }
        // The same supports, with other values or with a degree of freedom the point does not have.
        for b in [held, [None, None, Some(1e-3), zero, zero, None], [zero; 6]] {
            slab(held, b).superposable(&both).unwrap_or_else(|e| panic!("{b:?}: {e}"));
        }
    }

    /// A coupled reference point has the degrees of freedom its coupling ties; one that nothing
    /// acts on has none.
    #[test]
    fn a_reference_point_has_the_degrees_of_freedom_that_act() {
        let both = combination(&[("A", 1.0), ("B", 1.0)]);
        let zero = Some(0.0);
        let pinned = [zero, zero, zero, None, None, None];
        let with = |coupling: Option<(CouplingKind, &[u8])>, b| {
            let mut m = model(fixed(), fixed());
            m.add_reference_point("RP", crate::ReferencePoint { xyz: [0.5, 0.5, 2.0], label: 50 }).unwrap();
            m.add_set("top", Set { nodes: vec![5, 6, 7, 8], ..Set::default() }).unwrap();
            if let Some((kind, dofs)) = coupling {
                let coupling = json!({"reference_point": "RP", "set": "top", "kind": kind, "dofs": dofs});
                m.add_coupling("tie", serde_json::from_value(coupling).unwrap()).unwrap();
            }
            for (step, values) in [("A", [zero; 6]), ("B", b)] {
                let name = format!("point{step}");
                m.add_boundary_condition(&name, BoundaryCondition::Displacement { target: Target::ReferencePoint("RP".into()), values }).unwrap();
                m.set_boundary_condition_active(step, &name, true).unwrap();
            }
            m.superposable(&both)
        };
        for coupling in [(CouplingKind::Kinematic, &[1, 2, 3][..]), (CouplingKind::Distributing, &[1, 2, 3, 4, 5, 6])] {
            let e = with(Some(coupling), pinned).unwrap_err().to_string();
            assert!(e.contains("reference point `RP` is held about X in `A`, not in `B`"), "{e}");
        }
        with(Some((CouplingKind::Distributing, &[1, 2, 3])), pinned).unwrap();
        with(None, [None, zero, None, None, None, None]).unwrap();
        let e = with(Some((CouplingKind::Distributing, &[1, 2, 3])), [zero, zero, None, zero, zero, zero]).unwrap_err().to_string();
        assert!(e.contains("reference point `RP` is held along Z in `A`, not in `B`"), "{e}");
    }

    #[test]
    fn a_part_that_does_not_follow_the_load_is_refused() {
        let mut m = model(fixed(), fixed());
        let both = combination(&[("A", 1.0), ("B", 1.0)]);
        // An initial temperature alone strains nothing.
        m.set_initial_field("Warm", InitialField::Temperature { values: BTreeMap::from([(1, 300.0)]), source: String::new() }).unwrap();
        m.superposable(&both).unwrap();
        let mut hot = m.clone();
        hot.add_load("Heat", Load::Temperature { target: base(), value: 400.0 }).unwrap();
        hot.set_load_active("B", "Heat", true).unwrap();
        let e = hot.superposable(&both).unwrap_err().to_string();
        assert!(e.contains("step `B` has a thermal strain (load `Heat`)"), "{e}");
        hot.superposable(&combination(&[("A", 2.0)])).unwrap();
        m.set_initial_field("Weld", InitialField::Stress { values: BTreeMap::from([(1, [1.0; 6])]), source: String::new() }).unwrap();
        let e = m.superposable(&both).unwrap_err().to_string();
        assert!(e.contains("step `A` starts from an initial stress (initial field `Weld`)"), "{e}");
    }

    #[test]
    fn contacts_and_later_edits_are_named() {
        let mut m = model(fixed(), fixed());
        let both = combination(&[("A", 1.0), ("B", 1.0)]);
        m.add_combination("Both", both.clone()).unwrap();
        let warned = |m: &Model| m.check().into_iter().filter(|d| d.subject == "combination `Both`").map(|d| d.message).collect::<Vec<_>>();
        assert!(warned(&m).is_empty());
        // The supports of one step change after the combination was defined.
        m.set_boundary_condition_active("B", "holdB", false).unwrap();
        assert!(matches!(warned(&m).as_slice(), [w] if w.contains("hold different degrees of freedom")), "{:?}", warned(&m));
        m.set_boundary_condition_active("B", "holdB", true).unwrap();
        m.add_contact("touch", serde_json::from_value(json!({"surfaces": {"type": "general"}})).unwrap()).unwrap();
        let e = m.superposable(&both).unwrap_err().to_string();
        assert!(e.contains("contact `touch`") && e.contains("not proportional"), "{e}");
    }
}
