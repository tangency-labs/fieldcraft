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
/// picked box), a local size's other regions and an edge seed's constraint.
pub(crate) fn hidden(id: &str, target: Option<Target>, params: &Map<String, Value>) -> Vec<&'static str> {
    let mut out: Vec<&'static str> = match target {
        Some(Target::Edges) => vec!["edges"],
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
        out.extend(SizeRegion::ALL.into_iter().filter(|r| *r != region || matches!(r, SizeRegion::Faces | SizeRegion::Bodies)).map(SizeRegion::key));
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
        ("mesh.size.set", Some(Target::Faces)) if empty("faces") => Some("Click the faces to refine in the view."),
        ("mesh.size.set", Some(Target::Bodies)) if empty("bodies") => Some("Click the bodies to refine in the view."),
        ("geometry.midsurface", Some(Target::Body)) if empty("body") => Some("Click the solid in the view."),
        (_, Some(Target::Body)) if empty("body") => Some("Click the body to check in the view."),
        ("geometry.faces.merge", _) if params.get("faces").and_then(Value::as_array).is_none_or(|f| f.len() < 2) => {
            Some("Click two or more faces of one body to merge in the view.")
        }
        ("geometry.face.split", _) if empty("face") => Some("Click the face to split in the view."),
        ("geometry.face.absorb", Some(Target::Face)) if empty("face") => Some("Click the face to absorb in the view, or choose From check."),
        (_, Some(Target::Set)) if empty("set") && !crate::selection::optional(id, &Value::Object(params.clone()), "set") => {
            Some("Click the region in the view, or choose a set.")
        }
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
        assert_eq!(size(json!({"size": 2})), ["bodies", "box", "faces", "sphere"]);
        assert_eq!(size(json!({"size": 2, "box": {}})), ["bodies", "faces", "sphere"]);
        assert_eq!(size(json!({"size": 2, "sphere": {}})), ["bodies", "box", "faces"]);
        let seed = json!({"edges": [], "count": 4}).as_object().cloned().unwrap_or_default();
        assert_eq!(hidden("mesh.seed.edge", Some(Target::Edges), &seed), ["edges", "constraint"]);
        assert_eq!(waits("mesh.seed.edge", Some(Target::Edges), &seed, false), Some("Click the edges to seed in the view."));
        let given = json!({"edges": [{"body": "B", "edge": "E1"}]}).as_object().cloned().unwrap_or_default();
        assert_eq!(waits("mesh.seed.edge", Some(Target::Edges), &given, true), Some("Give the element size along each edge."));
        assert!(said_by_card("edges/0/edge", &["edges"]) && !said_by_card("size", &["edges"]));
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

    /// New Load waits for a region only while the chosen type has one to give and lacks it: a
    /// gravity or centrifugal load with none acts on the whole model, a dipole or a plane wave has
    /// none, and a temperature field keeps it in its target.
    #[test]
    fn a_load_waits_only_for_a_region_its_type_needs() {
        use fieldcraft_engine::schema::Kind;
        let id = "model.load.create";
        let form = fieldcraft_engine::find_command(id).and_then(|c| c.form).unwrap();
        let types = form.iter().find_map(|f| if let Kind::Variants { variants, .. } = f.kind { Some(variants) } else { None }).unwrap();
        let waiting = |p: &Value| waits(id, crate::selection::target(id, p), p.as_object().unwrap(), false).is_some();
        let mut free = Vec::new();
        for v in types {
            let mut p = json!({"name": "L", "type": v.tag});
            if !waiting(&p) {
                free.push(v.tag);
                continue;
            }
            // The one field it asks for is the one the type has, and filling it is enough.
            let key = if v.fields.iter().any(|f| f.key == "target") { "target" } else { "set" };
            p[key] = if key == "set" { json!("A") } else { json!({"set": "A"}) };
            assert!(!waiting(&p), "{p}");
        }
        free.sort_unstable();
        assert_eq!(free, ["centrifugal", "dipole", "gravity", "plane_wave"]);
    }

    /// `fields`' values in `params` that the engine needs: the required ones, and the first
    /// alternative of each exactly-one-of row.
    fn only_needed(fields: &[Field], params: &mut Map<String, Value>) {
        let mut rows = Vec::new();
        for f in fields {
            if let (Kind::Variants { tag, .. }, "") = (f.kind, f.key) {
                if let Some(v) = params.get(tag).and_then(Value::as_str).and_then(|t| f.kind.variant(t)) {
                    only_needed(v.fields, params);
                }
                continue;
            }
            let first = !f.one_of.is_empty() && !rows.contains(&f.one_of);
            rows.push(f.one_of);
            if !f.required && !first {
                params.remove(f.key);
                continue;
            }
            match (f.kind, params.get_mut(f.key)) {
                (Kind::Group(inner) | Kind::NameOr { fields: inner, .. }, Some(Value::Object(o))) => only_needed(inner, o),
                (Kind::Rows { fields: inner, .. }, Some(Value::Array(rows))) => {
                    rows.iter_mut().filter_map(Value::as_object_mut).for_each(|o| only_needed(inner, o));
                }
                (Kind::Variants { tag, .. }, Some(Value::Object(o))) => {
                    if let Some(v) = o.get(tag).and_then(Value::as_str).and_then(|t| f.kind.variant(t)) {
                        only_needed(v.fields, o);
                    }
                }
                _ => {}
            }
        }
    }

    /// Create is ready once a form holds what the engine needs, for every variant of every command:
    /// a form cannot wait for a region, a pick or a value its command runs without. The three that
    /// do ask for more take one of several fields, or two faces, which no field can say.
    #[test]
    fn no_form_waits_for_what_its_command_does_not_need() {
        let ctx = egui::Context::default();
        let (mut waiting, mut checked) = (std::collections::BTreeSet::new(), 0);
        for c in fieldcraft_engine::commands() {
            let Some(form) = c.form else { continue };
            for full in crate::form::tests::examples(form) {
                let mut needed = full.clone();
                only_needed(form, &mut needed);
                for params in [full, needed] {
                    checked += 1;
                    let given = Value::Object(params.clone());
                    let problems = crate::form::messages(form, &params);
                    assert!(problems.is_empty(), "{} {given}: {problems:?}", c.id);
                    let salt = egui::Id::unique(c.id);
                    let mut line = None;
                    let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                        line = waits(c.id, crate::selection::target(c.id, &given), &params, by_size(ui, salt, form, &params))
                            .or_else(|| crate::material_form::waits(c.id, &params))
                            .map(str::to_string)
                            .or_else(|| crate::form::one_of_waits(ui, salt, form, &params));
                    });
                    out.textures_delta.clear();
                    if let Some(line) = line {
                        waiting.insert(format!("{}: {line}", c.id));
                    }
                }
            }
        }
        assert!(checked > 500, "{checked} forms");
        let expected = [
            "geometry.face.absorb: Click the face to absorb in the view, or choose From check.",
            "geometry.faces.merge: Click two or more faces of one body to merge in the view.",
            "mesh.size.set: Click the faces to refine in the view.",
        ];
        assert!(waiting.iter().eq(expected.iter()), "{waiting:#?}");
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
