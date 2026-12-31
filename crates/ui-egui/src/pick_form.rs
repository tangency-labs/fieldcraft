//! What a command form that takes the view's picks draws in place of a Target row: the rows of
//! options a one-of choice of the picks takes (a local size's region, an edge seed's
//! constraint), which fields the card draws itself, and the plain hint Run waits with. The
//! picks flow into the parameters as they are made (`ModelApp::follow_form_picks`).

use egui::Id;
use fieldcraft_engine::schema::{Field, Kind};
use fieldcraft_model::{Entity, GeometryRef};
use serde_json::{Map, Value, json};
use solidcraft_ui_kit as kit;

use crate::selection::{SizeRegion, Target};

/// Whether command `id`'s form takes a division by count or size (the edge seeds).
pub(crate) fn divides(id: &str) -> bool {
    matches!(id, "mesh.seed.edge" | "mesh.seed.face")
}

/// Whether a seed's form keyed by `form` divides by size: its Divide by row shows Size
/// ([`crate::form::one_of_shown`]).
pub(crate) fn by_size(ui: &egui::Ui, form: Id, fields: &'static [Field], params: &Map<String, Value>) -> bool {
    crate::form::one_of_shown(ui, form, fields, "count", params) == Some("size")
}

/// The top-level fields of command `id`'s form the card draws itself: the picks (shown in the
/// picked box), a refinement's other regions, its growth rate while it has none of its own and
/// its midside nodes, and an edge seed's constraint.
pub(crate) fn hidden(id: &str, target: Option<Target>, params: &Map<String, Value>) -> Vec<&'static str> {
    let mut out: Vec<&'static str> = match target {
        Some(Target::Edges) => vec!["edges"],
        Some(Target::Vertices) => vec!["vertices"],
        Some(Target::Faces) => vec!["faces"],
        Some(Target::Bodies) => vec!["bodies"],
        Some(Target::Body) => vec!["body"],
        Some(Target::Face) => vec!["face", "into"],
        _ => Vec::new(),
    };
    match id {
        // Its row chooses between a face and the check's findings.
        "geometry.face.absorb" => out.push("from_check"),
        // A body is picked; an imported surface is chosen by its field.
        "mesh.surface.check" => out.extend(["body"].into_iter().chain(target.map(|_| "surface"))),
        _ => {}
    }
    // A datum point placed at a pick says where in its At box.
    if matches!(id, "geometry.datum.point" | "geometry.datum.point.edit") && picked_at(params).is_some() {
        out.push("by");
    }
    if id == "mesh.size.set" {
        let region = SizeRegion::of(&Value::Object(params.clone()));
        out.extend(SizeRegion::ALL.into_iter().filter(|r| *r != region || r.picked()).map(SizeRegion::key));
        out.push("project_midside");
        if params.get("growth").is_none_or(Value::is_null) {
            out.push("growth");
        }
        out.sort_unstable();
        out.dedup();
    }
    if divides(id) {
        out.push("constraint");
    }
    out
}

/// Draw the Tet meshing mode and the selected local size region without a redundant checkbox.
pub(crate) fn chosen(id: &str, params: &Map<String, Value>) -> Vec<&'static str> {
    if id == "mesh.tet.generate" {
        // The mode already includes Automatic. A second on/off control would be ambiguous.
        return vec!["meshing"];
    }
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

/// A refinement's Refine by row: Point, Edge, Face, Body, Box or Sphere ([`choose_region`]). Returns
/// whether `params` changed.
pub(crate) fn region_row(ui: &mut egui::Ui, params: &mut Map<String, Value>) -> bool {
    let now = SizeRegion::of(&Value::Object(params.clone()));
    let labels = SizeRegion::ALL.map(SizeRegion::label);
    let targets = ["form:region:vertices", "form:region:edges", "form:region:faces", "form:region:bodies", "form:region:box", "form:region:sphere"];
    let index = SizeRegion::ALL.iter().position(|r| *r == now).unwrap_or(0);
    let Some(region) = options_row(ui, "Refine by", &labels, &targets, index).and_then(|i| SizeRegion::ALL.get(i).copied()) else { return false };
    choose_region(params, region);
    true
}

/// Put `params` on `region`, clearing the others' parameters: an empty list holds the choice until
/// something is picked, and Box and Sphere start empty for their fields.
fn choose_region(params: &mut Map<String, Value>, region: SizeRegion) {
    for r in SizeRegion::ALL {
        params.remove(r.key());
    }
    // Faces are what a refinement without a region is on.
    if region != SizeRegion::Faces {
        params.insert(region.key().into(), if region.picked() { json!([]) } else { json!({}) });
    }
}

/// A refinement's Control growth rate checkbox: on, it has a `growth` of its own, starting at the
/// model's `rate`, and its field shows; off, the model's. Returns whether `params` changed.
pub(crate) fn growth_row(ui: &mut egui::Ui, params: &mut Map<String, Value>, rate: f64) -> bool {
    let mut on = params.get("growth").is_some_and(|v| !v.is_null());
    if !kit::checkbox(ui, "Control growth rate", &mut on).changed() {
        return false;
    }
    control_growth(params, on.then_some(rate));
    true
}

fn control_growth(params: &mut Map<String, Value>, rate: Option<f64>) {
    match rate {
        Some(rate) => params.insert("growth".into(), json!(rate)),
        None => params.remove("growth"),
    };
}

/// What a refinement's Project midside nodes row offers, with its `project_midside`.
const MIDSIDE: [(&str, &str, Option<bool>); 3] =
    [("By mesher", "form:midside:mesher", None), ("Yes", "form:midside:yes", Some(true)), ("No", "form:midside:no", Some(false))];

/// A refinement's Project midside nodes row: as the mesher does, on the geometry or on the straight
/// line between the corners. Returns whether `params` changed.
pub(crate) fn midside_row(ui: &mut egui::Ui, params: &mut Map<String, Value>) -> bool {
    let now = params.get("project_midside").and_then(Value::as_bool);
    let index = MIDSIDE.iter().position(|m| m.2 == now).unwrap_or(0);
    let picked = options_row(ui, "Project midside nodes", &MIDSIDE.map(|m| m.0), &MIDSIDE.map(|m| m.1), index);
    let Some((.., project)) = picked.and_then(|i| MIDSIDE.get(i).copied()) else { return false };
    choose_midside(params, project);
    true
}

fn choose_midside(params: &mut Map<String, Value>, project: Option<bool>) {
    match project {
        Some(project) => params.insert("project_midside".into(), json!(project)),
        None => params.remove("project_midside"),
    };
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

/// Absorb's row: a picked face, or every small face the last Check Geometry found (`from_check`).
/// Returns whether `params` changed.
pub(crate) fn absorb_row(ui: &mut egui::Ui, params: &mut Map<String, Value>) -> bool {
    let from_check = params.get("from_check") == Some(&Value::Bool(true));
    let Some(chosen) = options_row(ui, "Absorb", &["A face", "From check"], &["form:absorb:face", "form:absorb:check"], usize::from(from_check))
    else {
        return false;
    };
    params.remove("face");
    params.remove("into");
    if chosen == 1 {
        params.insert("from_check".into(), json!(true));
    } else {
        params.remove("from_check");
    }
    true
}

/// Check Surface's row, when the model has imported surfaces: a picked body, or an imported
/// surface (the first, until its field says another). Returns whether `params` changed.
pub(crate) fn surface_row(ui: &mut egui::Ui, params: &mut Map<String, Value>) -> bool {
    let surface = params.get("surface").is_some_and(|v| !v.is_null());
    let Some(chosen) = options_row(ui, "Check", &["A body", "Imported surface"], &["form:check:body", "form:check:surface"], usize::from(surface))
    else {
        return false;
    };
    params.remove("body");
    params.remove("surface");
    if chosen == 1 {
        params.insert("surface".into(), json!(0));
    }
    true
}

/// The vertex, edge or face (its centre) a datum point's definition at a pick names: what its
/// At box says.
pub(crate) fn picked_at(params: &Map<String, Value>) -> Option<GeometryRef> {
    let by = params.get("by")?;
    let body = by.get("body").and_then(Value::as_str)?;
    let name = |key: &str| by.get(key).and_then(Value::as_str).map(str::to_string);
    let entity = match by.get("type").and_then(Value::as_str)? {
        "vertex" => Entity::Vertex(name("vertex")?),
        "edge" => Entity::Edge(name("edge")?),
        "face_centre" => Entity::Face(name("face")?),
        _ => return None,
    };
    GeometryRef::new(body, entity).ok()
}

/// A box of what a form holds from the picks: `title`, the `value` in words and a `note`, with
/// Clear when `clear`; returns whether Clear was clicked.
pub(crate) fn held_box(ui: &mut egui::Ui, title: &str, value: &str, note: Option<&str>, clear: bool, target: &str) -> bool {
    let k = solidcraft_theme::Tokens::get();
    crate::mesher_form::bordered(ui, title, k.text_dim, None, target, |ui| {
        ui.horizontal(|ui| {
            ui.vertical(|ui| {
                ui.add(egui::Label::new(egui::RichText::new(value).strong().color(k.form_ink)).wrap());
                if let Some(note) = note {
                    ui.add(egui::Label::new(egui::RichText::new(note).size(k.font_small).color(k.text_dim)).wrap());
                }
            });
            clear && ui.with_layout(egui::Layout::right_to_left(egui::Align::Min), |ui| kit::text_button(ui, "Clear", true).clicked()).inner
        })
        .inner
    })
}

/// The plain line Run waits with while the form lacks its picks (or, for an edge seed, its count
/// or size, `by_size` telling which it shows); `None` once it has them.
pub(crate) fn waits(id: &str, target: Option<Target>, params: &Map<String, Value>, by_size: bool) -> Option<&'static str> {
    let empty = |key: &str| params.get(key).is_none_or(|v| v.is_null() || v.as_array().is_some_and(Vec::is_empty));
    let picks = match (id, target) {
        ("mesh.seed.edge", _) if empty("edges") => Some("Click the edges to seed in the view."),
        ("mesh.seed.face", _) if empty("faces") => Some("Click the faces to seed in the view."),
        ("model.fluid_region.boundary", _) if empty("faces") => Some("Click the faces for this boundary in the view."),
        ("model.fluid_region.boundary", _)
            if params.get("faces").and_then(Value::as_array).is_some_and(|f| f.len() > fieldcraft_engine::schema::MAX_ROWS) =>
        {
            Some("Too many faces selected.")
        }

        ("mesh.size.set", Some(Target::Vertices)) if empty("vertices") => Some("Click the points to refine at in the view."),
        ("mesh.size.set", Some(Target::Edges)) if empty("edges") => Some("Click the edges to refine in the view."),
        ("mesh.size.set", Some(Target::Faces)) if empty("faces") => Some("Click the faces to refine in the view."),
        ("mesh.size.set", Some(Target::Bodies)) if empty("bodies") => Some("Click the bodies to refine in the view."),
        ("geometry.midsurface", Some(Target::Body)) if empty("body") => Some("Click the solid in the view."),
        (_, Some(Target::Body)) if empty("body") => Some("Click the body to check in the view."),
        ("geometry.faces.merge", _) if params.get("faces").and_then(Value::as_array).is_none_or(|f| f.len() < 2) => {
            Some("Click two or more faces of one body to merge in the view.")
        }
        ("geometry.face.split", _) if empty("face") => Some("Click the face to split in the view."),
        ("geometry.face.absorb", Some(Target::Face)) if empty("face") => Some("Click the face to absorb in the view, or choose From check."),
        (_, Some(Target::Set)) if empty("set") => Some("Click the region in the view, or choose a set."),
        (_, Some(Target::TargetSet)) if params.get("target").is_none_or(Value::is_null) => Some("Click the region in the view, or choose a target."),
        _ => None,
    };
    picks.or_else(|| match by_size {
        _ if !divides(id) => None,
        false if empty("count") => Some("Give the number of elements along each edge."),
        true if empty("size") => Some("Give the element size along each edge."),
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
    /// region's fields; an edge seed hides its constraint.
    #[test]
    fn the_card_draws_the_picks_and_the_one_of_choices() {
        let size = |p: Value| {
            let o = p.as_object().cloned().unwrap_or_default();
            let mut h = hidden("mesh.size.set", crate::selection::target("mesh.size.set", &p), &o);
            h.sort_unstable();
            h
        };
        let all = ["bodies", "box", "edges", "faces", "growth", "project_midside", "sphere", "vertices"];
        let but = |shown: &str| all.into_iter().filter(|k| *k != shown).collect::<Vec<_>>();
        assert_eq!(size(json!({"size": 2})), all);
        assert_eq!(size(json!({"size": 2, "edges": []})), all);
        assert_eq!(size(json!({"size": 2, "vertices": []})), all);
        assert_eq!(size(json!({"size": 2, "box": {}})), but("box"));
        assert_eq!(size(json!({"size": 2, "sphere": {}})), but("sphere"));
        assert_eq!(size(json!({"size": 2, "growth": 0.1})), but("growth"), "a rate of its own shows");
        let seed = json!({"edges": [], "count": 4}).as_object().cloned().unwrap_or_default();
        assert_eq!(hidden("mesh.seed.edge", Some(Target::Edges), &seed), ["edges", "constraint"]);
        assert_eq!(waits("mesh.seed.edge", Some(Target::Edges), &seed, false), Some("Click the edges to seed in the view."));
        let given = json!({"edges": [{"body": "B", "edge": "E1"}]}).as_object().cloned().unwrap_or_default();
        assert_eq!(waits("mesh.seed.edge", Some(Target::Edges), &given, true), Some("Give the element size along each edge."));
        assert!(said_by_card("edges/0/edge", &["edges"]) && !said_by_card("size", &["edges"]));
    }

    /// A refinement's rows: one region at a time, each held empty until it is picked; a growth rate
    /// of its own, or the model's; and its midside nodes, or the mesher's choice.
    #[test]
    fn a_refinement_is_by_one_region_with_its_options() {
        let mut p = json!({"name": "Size-1", "size": 2, "faces": [{"body": "B", "face": "F1"}]}).as_object().cloned().unwrap_or_default();
        for region in SizeRegion::ALL {
            choose_region(&mut p, region);
            let v = Value::Object(p.clone());
            assert_eq!(SizeRegion::of(&v), region);
            let held = SizeRegion::ALL.into_iter().filter(|r| p.contains_key(r.key())).count();
            assert_eq!(held, usize::from(region != SizeRegion::Faces), "{v}");
            let target = crate::selection::target("mesh.size.set", &v);
            assert_eq!((target.is_some(), waits("mesh.size.set", target, &p, false).is_some()), (region.picked(), region.picked()), "{v}");
        }
        control_growth(&mut p, Some(0.3));
        assert_eq!(p.get("growth"), Some(&json!(0.3)));
        control_growth(&mut p, None);
        for (_, _, project) in MIDSIDE {
            choose_midside(&mut p, project);
            assert_eq!(p.get("project_midside").and_then(Value::as_bool), project);
        }
        choose_midside(&mut p, None);
        assert!(!p.contains_key("growth") && !p.contains_key("project_midside"));
        // The fields are the command's: its form has every key the rows write.
        let form = fieldcraft_engine::find_command("mesh.size.set").and_then(|c| c.form).unwrap_or_default();
        let keys = SizeRegion::ALL.map(SizeRegion::key).into_iter().chain(["growth", "project_midside"]);
        for key in keys {
            assert!(form.iter().any(|f| f.key == key), "{key}");
        }
    }

    /// The geometry forms hide what their picks and rows hold, and Run waits for the picks.
    #[test]
    fn geometry_forms_wait_for_their_picks() {
        let p = |v: Value| v.as_object().cloned().unwrap_or_default();
        let absorb = p(json!({"name": "Absorb-1"}));
        assert_eq!(hidden("geometry.face.absorb", Some(Target::Face), &absorb), ["face", "into", "from_check"]);
        assert!(waits("geometry.face.absorb", Some(Target::Face), &absorb, false).is_some());
        assert_eq!(waits("geometry.face.absorb", None, &p(json!({"from_check": true})), false), None);
        let merge = p(json!({"faces": [{"body": "B", "face": "F1"}]}));
        assert!(waits("geometry.faces.merge", Some(Target::Faces), &merge, false).is_some(), "two faces at least");
        let check = hidden("mesh.surface.check", None, &p(json!({"surface": 0})));
        assert_eq!(check, ["body"]);
        assert_eq!(waits("mesh.surface.check", Some(Target::Body), &p(json!({})), false), Some("Click the body to check in the view."));
        let at = p(json!({"by": {"type": "face_centre", "body": "Plate", "face": "F3:top"}}));
        assert_eq!(picked_at(&at), GeometryRef::face("Plate", "F3:top").ok());
        assert!(hidden("geometry.datum.point", Some(Target::DatumPoint), &at).contains(&"by"));
        assert_eq!(picked_at(&p(json!({"by": {"type": "coordinates", "point": [0, 0, 0]}}))), None);
    }

    #[test]
    fn fluid_region_boundary_waits_for_faces() {
        let p = |v: Value| v.as_object().cloned().unwrap_or_default();
        assert_eq!(hidden("model.fluid_region.boundary", Some(Target::Faces), &p(json!({}))), ["faces"]);
        assert_eq!(
            waits("model.fluid_region.boundary", Some(Target::Faces), &p(json!({})), false),
            Some("Click the faces for this boundary in the view.")
        );
        assert_eq!(
            waits("model.fluid_region.boundary", Some(Target::Faces), &p(json!({"faces": []})), false),
            Some("Click the faces for this boundary in the view.")
        );
        assert_eq!(waits("model.fluid_region.boundary", Some(Target::Faces), &p(json!({"faces": [{"body": "Wake", "face": "left"}]})), false), None);
        let too_many: Vec<Value> = (0..=fieldcraft_engine::schema::MAX_ROWS).map(|i| json!({"body": "Wake", "face": format!("F{i}")})).collect();
        assert_eq!(
            waits("model.fluid_region.boundary", Some(Target::Faces), &p(json!({"faces": too_many})), false),
            Some("Too many faces selected.")
        );
    }
}
