//! What a command form that takes the view's picks draws in place of a Target row: the rows of
//! options a one-of choice takes (a local size's region, an edge seed's count or size and its
//! constraint), which fields the card draws itself, and the plain hint Run waits with. The
//! picks flow into the parameters as they are made (`ModelApp::follow_form_picks`).

use egui::Id;
use fieldcraft_engine::schema::{Field, Kind};
use serde_json::{Map, Value, json};
use solidcraft_ui_kit as kit;

use crate::selection::{SizeRegion, Target};

/// How an edge seed divides its edges: by a count or by an element size.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Divide {
    Count,
    Size,
}

impl Divide {
    /// The parameter that holds it.
    fn key(self) -> &'static str {
        match self {
            Divide::Count => "count",
            Divide::Size => "size",
        }
    }

    /// The way `params` divide: by size when they give one, else by count.
    fn of(params: &Map<String, Value>) -> Divide {
        if params.get("size").is_some_and(|v| !v.is_null()) { Divide::Size } else { Divide::Count }
    }
}

/// Whether command `id`'s form takes a division by count or size (the edge seeds).
pub(crate) fn divides(id: &str) -> bool {
    matches!(id, "mesh.seed.edge" | "mesh.seed.face")
}

/// The division the form shows, kept per opening (`form`, the form's widget salt): the user's
/// choice, else the one its parameters hold.
pub(crate) fn divide(ui: &egui::Ui, form: Id, params: &Map<String, Value>) -> Divide {
    ui.data(|d| d.get_temp::<bool>(form.with("divide_by_size")))
        .map_or_else(|| Divide::of(params), |size| if size { Divide::Size } else { Divide::Count })
}

/// The top-level fields of command `id`'s form the card draws itself: the picks (shown in the
/// picked box), a local size's other regions, an edge seed's other division and its constraint.
pub(crate) fn hidden(id: &str, target: Option<Target>, params: &Map<String, Value>, divide: Divide) -> Vec<&'static str> {
    let mut out: Vec<&'static str> = match target {
        Some(Target::Edges) => vec!["edges"],
        Some(Target::Faces) => vec!["faces"],
        Some(Target::Bodies) => vec!["bodies"],
        _ => Vec::new(),
    };
    if id == "mesh.size.set" {
        let region = SizeRegion::of(&Value::Object(params.clone()));
        out.extend(SizeRegion::ALL.into_iter().filter(|r| *r != region || matches!(r, SizeRegion::Faces | SizeRegion::Bodies)).map(SizeRegion::key));
        out.sort_unstable();
        out.dedup();
    }
    if divides(id) {
        out.push(if divide == Divide::Count { Divide::Size.key() } else { Divide::Count.key() });
        out.push("constraint");
    }
    out
}

/// The optional groups a row of options chose, drawn without their own checkbox: a local
/// size's Box or Sphere region.
pub(crate) fn chosen(id: &str, params: &Map<String, Value>) -> Vec<&'static str> {
    if id != "mesh.size.set" {
        return Vec::new();
    }
    match SizeRegion::of(&Value::Object(params.clone())) {
        r @ (SizeRegion::Box | SizeRegion::Sphere) => vec![r.key()],
        _ => Vec::new(),
    }
}

/// A row of options under its small label: `labels`, the one at `index` highlighted; the one
/// clicked, if any.
pub(crate) fn options_row(ui: &mut egui::Ui, label: &str, labels: &[&str], targets: &[&str], index: usize) -> Option<usize> {
    crate::set_form::small_label(ui, label);
    let mut chosen = index;
    let enabled = vec![true; labels.len()];
    let config = kit::Segments { targets, enabled: &enabled, small: true, intrinsic: true, ..Default::default() };
    let id = targets.first().copied().unwrap_or(label);
    let clicked = ui.push_id(id, |ui| kit::segmented(ui, &mut chosen, labels, config)).inner;
    (clicked && chosen != index).then_some(chosen)
}

/// A local size's Region row: Faces, Bodies, Box or Sphere. Choosing one clears the others'
/// parameters; Box and Sphere start empty for their fields. Returns whether `params` changed.
pub(crate) fn region_row(ui: &mut egui::Ui, params: &mut Map<String, Value>) -> bool {
    let now = SizeRegion::of(&Value::Object(params.clone()));
    let labels = SizeRegion::ALL.map(SizeRegion::label);
    let targets = ["form:region:faces", "form:region:bodies", "form:region:box", "form:region:sphere"];
    let index = SizeRegion::ALL.iter().position(|r| *r == now).unwrap_or(0);
    let Some(region) = options_row(ui, "Region", &labels, &targets, index).and_then(|i| SizeRegion::ALL.get(i).copied()) else { return false };
    for r in SizeRegion::ALL {
        params.remove(r.key());
    }
    match region {
        SizeRegion::Faces => {}
        // An empty list holds the choice until a body is picked.
        SizeRegion::Bodies => {
            params.insert("bodies".into(), json!([]));
        }
        SizeRegion::Box | SizeRegion::Sphere => {
            params.insert(region.key().into(), json!({}));
        }
    }
    true
}

/// An edge seed's Divide by row: Count or Size. Choosing one clears the other. Returns whether
/// `params` changed.
pub(crate) fn divide_row(ui: &mut egui::Ui, form: Id, params: &mut Map<String, Value>, now: Divide) -> bool {
    let kinds = [Divide::Count, Divide::Size];
    let index = kinds.iter().position(|d| *d == now).unwrap_or(0);
    let Some(chosen) =
        options_row(ui, "Divide by", &["Count", "Size"], &["form:divide:count", "form:divide:size"], index).and_then(|i| kinds.get(i).copied())
    else {
        return false;
    };
    ui.data_mut(|d| d.insert_temp(form.with("divide_by_size"), chosen == Divide::Size));
    params.remove(now.key());
    true
}

/// An edge seed's Constraint row: the schema's choices for `constraint` in `fields`. Returns
/// whether `params` changed.
pub(crate) fn constraint_row(ui: &mut egui::Ui, fields: &[Field], params: &mut Map<String, Value>) -> bool {
    let Some(Kind::Choice(options)) = fields.iter().find(|f| f.key == "constraint").map(|f| f.kind) else { return false };
    let now = params.get("constraint").and_then(Value::as_str).unwrap_or_default();
    let index = options.iter().position(|(key, _)| *key == now).unwrap_or(0);
    let labels: Vec<&str> = options.iter().map(|(_, label)| *label).collect();
    let targets: Vec<String> = options.iter().map(|(key, _)| format!("form:constraint:{key}")).collect();
    let targets: Vec<&str> = targets.iter().map(String::as_str).collect();
    let Some((key, _)) = options_row(ui, "Constraint", &labels, &targets, index).and_then(|i| options.get(i)) else { return false };
    params.insert("constraint".into(), json!(key));
    true
}

/// The plain line Run waits with while the form lacks its picks (or, for an edge seed, its count
/// or size); `None` once it has them.
pub(crate) fn waits(id: &str, target: Option<Target>, params: &Map<String, Value>, divide: Divide) -> Option<&'static str> {
    let empty = |key: &str| params.get(key).is_none_or(|v| v.is_null() || v.as_array().is_some_and(Vec::is_empty));
    let picks = match (id, target) {
        ("mesh.seed.edge", _) if empty("edges") => Some("Click the edges to seed in the view."),
        ("mesh.seed.face", _) if empty("faces") => Some("Click the faces to seed in the view."),
        ("mesh.size.set", Some(Target::Faces)) if empty("faces") => Some("Click the faces to refine in the view."),
        ("mesh.size.set", Some(Target::Bodies)) if empty("bodies") => Some("Click the bodies to refine in the view."),
        (_, Some(Target::Body)) if empty("body") => Some("Click the solid in the view."),
        (_, Some(Target::Set)) if empty("set") => Some("Click the region in the view, or choose a set."),
        (_, Some(Target::TargetSet)) if params.get("target").is_none_or(Value::is_null) => Some("Click the region in the view, or choose a target."),
        _ => None,
    };
    picks.or_else(|| match divide {
        _ if !divides(id) => None,
        Divide::Count if empty("count") => Some("Give the number of elements along each edge."),
        Divide::Size if empty("size") => Some("Give the element size along each edge."),
        _ => None,
    })
}

/// The plain line for the fields still empty that the form needs (`Fill in Name and Element
/// size.`): the label of every problem (`Name: enter a name`) on a parameter `params` lacks,
/// outside the fields the card draws itself; `None` when none.
pub(crate) fn to_fill(problems: &[(String, String)], params: &Map<String, Value>, hidden: &[&str]) -> Option<String> {
    let empty = |path: &str| {
        let top = path.split(['/', '.', '[']).next().unwrap_or(path);
        params.get(top).is_none_or(|v| v.is_null() || v.as_str().is_some_and(|s| s.trim().is_empty()))
    };
    let mut labels: Vec<&str> = problems
        .iter()
        .filter(|(path, _)| !said_by_card(path, hidden) && empty(path))
        .filter_map(|(_, m)| m.split_once(": ").map(|(label, _)| label))
        .collect();
    labels.dedup();
    match labels.as_slice() {
        [] => None,
        [one] => Some(format!("Fill in {one}.")),
        [rest @ .., last] => Some(format!("Fill in {} and {last}.", rest.join(", "))),
    }
}

/// Whether `path`, a problem's path, is a field the card draws itself (`hidden`): its problem is
/// said by [`waits`] instead.
pub(crate) fn said_by_card(path: &str, hidden: &[&str]) -> bool {
    let top = path.split(['/', '.', '[']).next().unwrap_or(path);
    hidden.contains(&top)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A local size draws its picks and its other regions itself and shows only the chosen
    /// region's fields; an edge seed hides its other division and its constraint.
    #[test]
    fn the_card_draws_the_picks_and_the_one_of_choices() {
        let size = |p: Value| {
            let o = p.as_object().cloned().unwrap_or_default();
            let mut h = hidden("mesh.size.set", crate::selection::target("mesh.size.set", &p), &o, Divide::Count);
            h.sort_unstable();
            h
        };
        assert_eq!(size(json!({"size": 2})), ["bodies", "box", "faces", "sphere"]);
        assert_eq!(size(json!({"size": 2, "box": {}})), ["bodies", "faces", "sphere"]);
        assert_eq!(size(json!({"size": 2, "sphere": {}})), ["bodies", "box", "faces"]);
        let seed = json!({"edges": [], "count": 4}).as_object().cloned().unwrap_or_default();
        assert_eq!(hidden("mesh.seed.edge", Some(Target::Edges), &seed, Divide::Count), ["edges", "size", "constraint"]);
        assert_eq!(waits("mesh.seed.edge", Some(Target::Edges), &seed, Divide::Count), Some("Click the edges to seed in the view."));
        let given = json!({"edges": [{"body": "B", "edge": "E1"}]}).as_object().cloned().unwrap_or_default();
        assert_eq!(waits("mesh.seed.edge", Some(Target::Edges), &given, Divide::Size), Some("Give the element size along each edge."));
        assert!(said_by_card("edges/0/edge", &["edges"]) && !said_by_card("size", &["edges"]));
    }
}
