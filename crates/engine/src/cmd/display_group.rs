//! `results.display_group`: the part of the mesh the viewport, the pictures and the plots show, built up
//! from sets, sections, materials and elements by set operations.
//!
//! A group is kept as its operations, not as the elements they gave, so it follows a new mesh; what they
//! name that is gone is passed over. It is view state as a section is: not saved, not journalled, and it
//! leaves results current.

use std::collections::BTreeSet;

use fieldcraft_model::Model;
use serde_json::{Value, json};

use super::opt;
use crate::schema::{MAX_LABELS, MAX_NAMES};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most operations a group is built of.
const MAX_OPERATIONS: usize = 100;

pub const DISPLAY_GROUP: CommandSpec = CommandSpec {
    id: "results.display_group",
    label: "Display Group",
    params: r#"{"operation": "replace", "sets": ["Flange"], "sections": ["Wall"], "materials": ["Steel"], "elements": [1, 2]} | {"all": true} — shows a part of the mesh alone, in the viewport, pictures and result plots, whose contour range follows it. The elements named are those of the `sets` (of a set of faces, edges or nodes, the elements they are on), `sections` and `materials` together, and the `elements` by label. `operation` "replace" (default) shows these alone, "add" shows them too, "remove" takes them away and "intersect" keeps what is shown and among them; each starts from what the last left, at first the whole mesh. An operation that would leave nothing is refused. `all` (or view.show_all) shows the whole mesh again. A group follows a new mesh by its names. View state: not saved, no edit. Replies the elements `shown` and `hidden`"#,
    form: Some(super::forms::DISPLAY_GROUP),
    kind: CommandKind::Session,
    requires: &[],
    run,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Operation {
    Replace,
    Add,
    Remove,
    Intersect,
}

/// What one operation names.
#[derive(Clone, Debug, PartialEq)]
struct Change {
    operation: Operation,
    sets: Vec<String>,
    sections: Vec<String>,
    materials: Vec<String>,
    elements: Vec<u32>,
}

/// The operations a display group is made of, in order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DisplayGroup(Vec<Change>);

/// The elements of set `name`: its own, else those its faces, edges or nodes are on.
fn set_elements(m: &Model, name: &str, out: &mut BTreeSet<u32>) {
    let Some(set) = m.resolve_set_partial(name) else { return };
    out.extend(set.elements.iter().copied().chain(set.faces.iter().map(|f| f.element)).chain(set.edges.iter().map(|e| e.element)));
    if set.elements.is_empty() && set.faces.is_empty() && set.edges.is_empty() {
        let nodes: BTreeSet<u32> = set.nodes.into_iter().collect();
        out.extend(m.elements().iter().filter(|(_, e)| e.nodes.iter().any(|n| nodes.contains(n))).map(|(l, _)| *l));
    }
}

impl Change {
    /// The elements named, none when what it names selects none; `None` when all it named is gone.
    fn elements(&self, m: &Model) -> Option<BTreeSet<u32>> {
        let sections = m.sections().iter().filter(|(name, s)| self.sections.contains(name) || self.materials.contains(&s.material));
        let mut sets: BTreeSet<&str> = sections.map(|(_, s)| s.set.as_str()).collect();
        sets.extend(self.sets.iter().map(String::as_str).filter(|name| m.set(name).is_some()));
        let mut out: BTreeSet<u32> = self.elements.iter().copied().filter(|l| m.elements().contains_key(l)).collect();
        let named = self.sections.iter().any(|n| m.sections().contains_key(n)) || self.materials.iter().any(|n| m.materials().contains_key(n));
        if sets.is_empty() && out.is_empty() && !named {
            return None;
        }
        for name in sets {
            set_elements(m, name, &mut out);
        }
        Some(out)
    }
}

impl DisplayGroup {
    /// The elements shown; `None` for the whole mesh, also when nothing of the group is left.
    fn shown(&self, m: &Model) -> Option<BTreeSet<u32>> {
        let mut shown: Option<BTreeSet<u32>> = None;
        for change in &self.0 {
            let Some(named) = change.elements(m) else { continue };
            let before = || m.elements().keys().copied().collect::<BTreeSet<u32>>();
            // A group that a change of the mesh emptied shows the whole mesh ([`DisplayGroup::hides`]).
            let now = shown.take().filter(|now| !now.is_empty());
            shown = Some(match change.operation {
                Operation::Replace => named,
                Operation::Add => {
                    let mut all = now.unwrap_or_else(before);
                    all.extend(named);
                    all
                }
                Operation::Remove => {
                    let mut left = now.unwrap_or_else(before);
                    left.retain(|l| !named.contains(l));
                    left
                }
                Operation::Intersect => match now {
                    Some(mut left) => {
                        left.retain(|l| named.contains(l));
                        left
                    }
                    None => named,
                },
            });
        }
        shown
    }

    /// The elements the group hides: none when a new mesh left it empty.
    pub fn hides(&self, m: &Model) -> BTreeSet<u32> {
        match self.shown(m) {
            Some(shown) if !shown.is_empty() => m.elements().keys().copied().filter(|l| !shown.contains(l)).collect(),
            _ => BTreeSet::new(),
        }
    }
}

/// The names under `key`, each of which the model must have.
fn names(p: &Value, key: &str, exists: impl Fn(&str) -> bool) -> Result<Vec<String>> {
    let names: Vec<String> = opt(p, key)?.unwrap_or_default();
    if names.len() > MAX_NAMES {
        return Err(EngineError::invalid(key, format!("at most {MAX_NAMES} names")));
    }
    match names.iter().find(|n| !exists(n)) {
        Some(n) => Err(EngineError::invalid(key, format!("there is no `{}`", n.chars().take(100).collect::<String>()))),
        None => Ok(names),
    }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    if opt::<bool>(p, "all")? == Some(true) {
        s.display_group = None;
        return Ok(reply(s));
    }
    let operation = match opt::<String>(p, "operation")?.as_deref() {
        None | Some("replace") => Operation::Replace,
        Some("add") => Operation::Add,
        Some("remove") => Operation::Remove,
        Some("intersect") => Operation::Intersect,
        Some(_) => return Err(EngineError::invalid("operation", "must be \"replace\", \"add\", \"remove\" or \"intersect\"")),
    };
    let m = &s.model;
    let elements: Vec<u32> = opt(p, "elements")?.unwrap_or_default();
    if elements.len() > MAX_LABELS {
        return Err(EngineError::invalid("elements", format!("at most {MAX_LABELS} labels")));
    }
    if let Some(l) = elements.iter().find(|l| !m.elements().contains_key(l)) {
        return Err(EngineError::invalid("elements", format!("element {l} is not in the mesh")));
    }
    let change = Change {
        operation,
        sets: names(p, "sets", |n| m.set(n).is_some())?,
        sections: names(p, "sections", |n| m.sections().contains_key(n))?,
        materials: names(p, "materials", |n| m.materials().contains_key(n))?,
        elements,
    };
    if change.sets.is_empty() && change.sections.is_empty() && change.materials.is_empty() && change.elements.is_empty() {
        return Err(EngineError::Params("give one of `sets`, `sections`, `materials` or `elements`, or `all`".into()));
    }
    let mut group = s.display_group.clone().unwrap_or_default();
    // A replacement needs nothing of what came before it.
    if operation == Operation::Replace {
        group.0.clear();
    }
    if group.0.len() >= MAX_OPERATIONS {
        return Err(EngineError::invalid("operation", format!("the group has {MAX_OPERATIONS} operations: start again with \"replace\"")));
    }
    group.0.push(change);
    let shown = group.shown(m);
    if shown.as_ref().is_none_or(BTreeSet::is_empty) {
        return Err(EngineError::invalid("operation", "leaves no element to show"));
    }
    // Kept when it is the whole mesh too: its names may be of less later.
    s.display_group = Some(group);
    Ok(reply(s))
}

/// The elements the group shows and hides.
fn reply(s: &Session) -> Value {
    let hidden = s.display_group.as_ref().map_or(0, |g| g.hides(&s.model).len());
    json!({"shown": s.model.elements().len().saturating_sub(hidden), "hidden": hidden})
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cmd::solve::tests::cantilever;

    /// The cantilever of ten elements along X, with a set of its first four and one of its tip's nodes.
    fn bar() -> Session {
        let mut s = Session::default();
        cantilever(&mut s);
        s.execute("model.set.create", &json!({"name": "first", "elements": [1, 2, 3, 4]})).unwrap();
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        s
    }

    fn hidden(s: &Session) -> Vec<u32> {
        s.hidden_elements().into_iter().collect()
    }

    #[test]
    fn a_group_is_built_by_set_operations() {
        let mut s = bar();
        let (journal, revision) = (s.journal.len(), s.revision());
        let r = s.execute("results.display_group", &json!({"sets": ["first"]})).unwrap();
        assert_eq!(r, json!({"shown": 4, "hidden": 6}));
        assert_eq!(hidden(&s), [5, 6, 7, 8, 9, 10]);
        assert_eq!((s.journal.len(), s.revision()), (journal, revision), "view state, not an edit");
        s.execute("results.display_group", &json!({"operation": "remove", "elements": [1]})).unwrap();
        assert_eq!(hidden(&s), [1, 5, 6, 7, 8, 9, 10]);
        // The tip is a set of nodes: the element they are on.
        s.execute("results.display_group", &json!({"operation": "add", "sets": ["tip"]})).unwrap();
        assert_eq!(hidden(&s), [1, 5, 6, 7, 8, 9]);
        s.execute("results.display_group", &json!({"operation": "intersect", "elements": [2, 3, 9, 10]})).unwrap();
        assert_eq!(hidden(&s), [1, 4, 5, 6, 7, 8, 9]);

        // Everything of the only section or material is the whole mesh, as no group is.
        for (whole, group) in [(json!({"sections": ["bar"]}), true), (json!({"materials": ["Mat"]}), true), (json!({"all": true}), false)] {
            s.execute("results.display_group", &json!({"sets": ["first"]})).unwrap();
            assert_eq!(s.execute("results.display_group", &whole).unwrap(), json!({"shown": 10, "hidden": 0}));
            assert_eq!(s.display_group.is_some(), group);
        }
        s.execute("results.display_group", &json!({"operation": "remove", "sets": ["first"]})).unwrap();
        assert_eq!(hidden(&s), [1, 2, 3, 4], "from the whole mesh");
        s.execute("view.show_all", &json!({})).unwrap();
        assert!(hidden(&s).is_empty());
    }

    /// The drawing and the plot's range follow the group: the tip's half moves least at the middle.
    #[test]
    fn a_plot_shows_the_group_alone() {
        use crate::view::Palette;
        let mut s = bar();
        s.execute("results.contour", &json!({"step": "Bend", "field": "displacement"})).unwrap();
        let least = |s: &Session| crate::view::scene(s, &Palette::LIGHT).2.contour.map(|c| c.1.1).unwrap();
        assert_eq!(least(&s), 0.0, "the clamp");
        s.execute("results.display_group", &json!({"operation": "remove", "sets": ["first"]})).unwrap();
        assert!(least(&s) > 0.0);
        let x = s.model.node(5).unwrap().xyz[0];
        let (d, _) = crate::view::display(&s);
        assert!(!d.tris.is_empty() && d.tris.iter().flat_map(|t| t.p).all(|p| p.x >= x - 1e-12));
    }

    /// A material no section uses selects nothing: keeping what is in both leaves nothing, and is refused.
    #[test]
    fn an_unused_material_selects_nothing() {
        let mut s = bar();
        s.execute("model.material.create", &json!({"name": "Spare", "elastic": {"type": "isotropic", "young": 1, "poisson": 0}})).unwrap();
        s.execute("results.display_group", &json!({"sets": ["first"]})).unwrap();
        for operation in ["replace", "intersect"] {
            let e = s.execute("results.display_group", &json!({"operation": operation, "materials": ["Spare"]})).unwrap_err().to_string();
            assert!(e.contains("no element"), "{e}");
        }
        s.execute("results.display_group", &json!({"operation": "remove", "materials": ["Spare"]})).unwrap();
        assert_eq!(hidden(&s).len(), 6, "nothing taken away");
    }

    /// A group whose elements were all deleted shows the whole mesh, and the next operation starts from that.
    #[test]
    fn an_emptied_group_starts_again_from_the_whole_mesh() {
        let mut s = bar();
        s.execute("results.display_group", &json!({"sets": ["first"]})).unwrap();
        for label in 1..=4 {
            s.execute("mesh.element.remove", &json!({"label": label})).unwrap();
        }
        assert!(hidden(&s).is_empty());
        s.execute("results.display_group", &json!({"operation": "add", "elements": [5]})).unwrap();
        assert!(hidden(&s).is_empty(), "shown already");
        s.execute("results.display_group", &json!({"operation": "remove", "elements": [5]})).unwrap();
        assert_eq!(hidden(&s), [5]);
    }

    /// A group follows its names: a deleted set is passed over, and the mesh is whole without it.
    #[test]
    fn a_group_outlives_what_it_names() {
        let mut s = bar();
        s.execute("results.display_group", &json!({"sets": ["first"]})).unwrap();
        s.execute("model.set.delete", &json!({"name": "first"})).unwrap();
        assert!(hidden(&s).is_empty());
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(hidden(&s).len(), 6);
    }

    /// A set of the whole mesh is followed when it shrinks.
    #[test]
    fn a_group_follows_a_set_that_was_the_whole_mesh() {
        let mut s = bar();
        s.execute("model.set.create", &json!({"name": "part", "elements": (1..=10).collect::<Vec<u32>>()})).unwrap();
        s.execute("results.display_group", &json!({"sets": ["part"]})).unwrap();
        assert!(hidden(&s).is_empty());
        s.execute("model.set.edit", &json!({"name": "part", "elements": [1, 2]})).unwrap();
        assert_eq!(hidden(&s), [3, 4, 5, 6, 7, 8, 9, 10]);
    }

    #[test]
    fn hostile_params_are_refused() {
        let mut s = bar();
        s.execute("results.display_group", &json!({"sets": ["first"]})).unwrap();
        let before = s.display_group.clone();
        for p in [
            json!({}),
            json!({"sets": []}),
            json!({"sets": ["nope"]}),
            json!({"sections": ["nope"]}),
            json!({"materials": ["nope"]}),
            json!({"elements": [99]}),
            json!({"elements": [-1]}),
            json!({"elements": "all"}),
            json!({"operation": "xor", "sets": ["first"]}),
            json!({"operation": "remove", "sets": ["first"]}),
            json!({"operation": "intersect", "elements": [9]}),
            json!({"sets": vec!["first"; MAX_NAMES + 1]}),
        ] {
            let e = s.execute("results.display_group", &p).expect_err("an error");
            assert!(!matches!(e, EngineError::Internal { .. }), "{p} panicked: {e}");
            assert_eq!(s.display_group, before, "{p}");
        }
        for _ in 1..MAX_OPERATIONS {
            s.execute("results.display_group", &json!({"operation": "add", "elements": [5]})).unwrap();
        }
        assert!(s.execute("results.display_group", &json!({"operation": "add", "elements": [5]})).is_err(), "bounded");
    }
}
