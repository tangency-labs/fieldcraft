//! The material forms' Library and Custom sides: a new material starts from the cited library
//! (`model.material.library.add`), searched and filtered by family, with the empty form
//! (`model.material.create`) one click away.

use fieldcraft_model::DisplaySystem;
use fieldcraft_model::library::{self, Entry, FAMILIES, Property};
use serde_json::{Map, Value, json};
use solidcraft_ui_kit as kit;

/// The library form's command.
pub(crate) const LIBRARY: &str = "model.material.library.add";
/// The empty form's command.
pub(crate) const CUSTOM: &str = "model.material.create";
/// How tall the list of materials may get before it scrolls, in rows.
const ROWS: f32 = 9.0;
/// The family filter's first option.
const EVERY_FAMILY: &str = "All families";

/// The command a click on `id` opens: a new material starts in the library.
pub(crate) fn opens(id: &str) -> &str {
    if id == CUSTOM { LIBRARY } else { id }
}

/// The Library | Custom row of the form of `command`: the command of the side clicked.
pub(crate) fn source_row(ui: &mut egui::Ui, command: &str) -> Option<&'static str> {
    let sides = [LIBRARY, CUSTOM];
    let index = sides.iter().position(|c| *c == command)?;
    let targets = ["form:material:library", "form:material:custom"];
    crate::pick_form::options_row(ui, "Start from", &["Library", "Custom"], &targets, index).and_then(|i| sides.get(i).copied())
}

/// The library's materials of `family` (every one when empty) whose name, id, standard, grade,
/// condition or family holds every word of `query`, in the library's order.
fn matching(entries: &'static [Entry], query: &str, family: &str) -> Vec<&'static Entry> {
    let words: Vec<String> = query.split_whitespace().map(str::to_lowercase).collect();
    entries
        .iter()
        .filter(|e| family.is_empty() || e.family == family)
        .filter(|e| {
            let d = &e.designation;
            let text = [e.name.as_str(), &e.id, &d.standard, &d.grade, &d.condition, family_label(&e.family)].join(" ").to_lowercase();
            words.iter().all(|w| text.contains(w.as_str()))
        })
        .collect()
}

fn family_label(id: &str) -> &str {
    FAMILIES.iter().find(|(f, _)| *f == id).map_or(id, |(_, label)| *label)
}

/// What a material brings, a line per property in `units`: its value, or that it varies with
/// temperature; then the strengths, which no analysis reads, and the solid's or fluid's
/// properties the library has no source for.
fn details(e: &Entry, units: &DisplaySystem) -> Vec<String> {
    let mut out = vec![format!("{} {}, {}", e.designation.standard, e.designation.grade, e.designation.condition)];
    let mut missing = Vec::new();
    for p in Property::ALL {
        let relevant = match p {
            Property::Density | Property::Conductivity | Property::SpecificHeat => true,
            Property::Viscosity => e.is_fluid(),
            // Only a material that conducts otherwise through its thickness has one.
            Property::ThroughConductivity => false,
            _ => !e.is_fluid(),
        };
        if e.curves.contains_key(&p) {
            out.push(format!("{}: varies with temperature", sentence(p.name())));
        } else if let Some(v) = e.properties.get(&p).and_then(|d| p.quantity().format(d.value, units).ok()) {
            let only = if p.applied() { "" } else { " (for information)" };
            out.push(format!("{}: {v}{only}", sentence(p.name())));
        } else if relevant {
            missing.push(p.name());
        }
    }
    if !missing.is_empty() {
        out.push(format!("Not given: {}", missing.join(", ")));
    }
    out
}

fn sentence(s: &str) -> String {
    let mut c = s.chars();
    c.next().map(|first| first.to_uppercase().chain(c).collect()).unwrap_or_default()
}

/// The library browser of the form keyed by `form`: the search, the family filter, the materials
/// and what the chosen one brings. Returns whether `params` changed (its `entry`).
pub(crate) fn browser(ui: &mut egui::Ui, form: egui::Id, units: &DisplaySystem, params: &mut Map<String, Value>) -> bool {
    let entries = match library::entries() {
        Ok(entries) => entries,
        Err(e) => {
            kit::status_line(ui, &e.to_string(), kit::StatusTone::Error);
            return false;
        }
    };
    let k = solidcraft_theme::Tokens::get();
    let (query_id, family_id) = (form.with("library_query"), form.with("library_family"));
    let mut query = ui.data(|d| d.get_temp::<String>(query_id)).unwrap_or_default();
    let mut family = ui.data(|d| d.get_temp::<String>(family_id)).unwrap_or_default();
    let search = kit::search_field(ui, form.with("library_search"), &mut query, "Name, grade or standard");
    solidcraft_ui_registry::publish_target("form:library:search", search.rect);
    ui.add_space(k.space_4);
    let labels: Vec<&str> = std::iter::once(EVERY_FAMILY).chain(FAMILIES.iter().map(|(_, label)| *label)).collect();
    let shown = if family.is_empty() { EVERY_FAMILY } else { family_label(&family) }.to_string();
    let width = ui.available_width();
    if let Some(i) = crate::fields::combo(ui, form.with("library_families"), &shown, &labels, width) {
        family = i.checked_sub(1).and_then(|i| FAMILIES.get(i)).map(|(id, _)| id.to_string()).unwrap_or_default();
    }
    ui.add_space(k.space_4);

    let found = matching(entries, &query, &family);
    let mut chosen = params.get("entry").and_then(Value::as_str).unwrap_or_default().to_string();
    // A material the search or the family hides is no longer chosen: Add never adds one not shown.
    let hidden = !chosen.is_empty() && !found.iter().any(|e| e.id == chosen);
    if hidden {
        params.remove("entry");
        chosen.clear();
    }
    let mut picked = None;
    if found.is_empty() {
        kit::status_line(ui, "No library material matches. Clear the search, or start from Custom.", kit::StatusTone::Dim);
    }
    egui::ScrollArea::vertical().id_salt(form.with("library_rows")).max_height(ROWS * kit::row_height()).auto_shrink([false, true]).show(ui, |ui| {
        ui.spacing_mut().item_spacing.y = 0.0;
        for e in &found {
            let row =
                kit::Row { icon: crate::browser::Def::Material.icon(), label: &e.name, name: true, selected: e.id == chosen, ..Default::default() };
            let r = kit::tree_row(ui, form.with(("library_row", &e.id)), &row);
            if let Some(rect) = r.rect {
                solidcraft_ui_registry::publish_target(&format!("form:library:{}", e.id), rect);
            }
            if r.clicked || r.double {
                picked = Some(e.id.clone());
            }
        }
    });
    ui.add_space(k.space_6);
    ui.data_mut(|d| {
        d.insert_temp(query_id, query);
        d.insert_temp(family_id, family);
    });
    let changed = picked.as_ref().is_some_and(|id| *id != chosen);
    if let Some(id) = picked.filter(|_| changed) {
        params.insert("entry".into(), json!(id));
    }
    let now = params.get("entry").and_then(Value::as_str);
    if let Some(e) = now.and_then(|id| entries.iter().find(|e| e.id == id)) {
        crate::mesher_form::bordered(ui, &e.name, k.text_dim, None, "form:library:details", |ui| {
            for line in details(e, units) {
                ui.add(egui::Label::new(egui::RichText::new(line).size(k.font_small).color(k.form_ink)).wrap());
            }
        });
    }
    changed || hidden
}

/// What Run waits for in the library form: a material.
pub(crate) fn waits(command: &str, params: &Map<String, Value>) -> Option<&'static str> {
    let empty = params.get("entry").and_then(Value::as_str).is_none_or(|e| e.is_empty());
    (command == LIBRARY && empty).then_some("Choose a material in the list.")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ids(query: &str, family: &str) -> Vec<&'static str> {
        matching(library::entries().unwrap(), query, family).into_iter().map(|e| e.id.as_str()).collect()
    }

    /// Every word has to match, in any field and any case, within the family chosen.
    #[test]
    fn the_library_is_searched_and_filtered() {
        assert_eq!(ids("", "").len(), library::entries().unwrap().len());
        assert_eq!(ids("  s355 ", ""), ["EN10025-S355"]);
        assert_eq!(ids("STEEL s355", ""), ["EN10025-S355"]);
        assert!(ids("s355", "titanium").is_empty() && ids("no such alloy", "").is_empty());
        assert_eq!(ids("", "titanium"), ["Ti6Al4V-annealed"]);
        for (family, _) in FAMILIES {
            assert!(!ids("", family).is_empty(), "{family}");
        }
    }

    /// A solid says its stiffness, and that its strengths are information only; a fluid has none
    /// of either to miss.
    #[test]
    fn a_material_says_what_it_brings() {
        let units = fieldcraft_engine::Session::default().units().clone();
        let of = |id: &str| details(library::entry(id).unwrap(), &units).join("\n");
        let steel = of("EN10025-S355");
        assert!(steel.contains("Young's modulus: ") && steel.contains("Density: "), "{steel}");
        assert!(steel.contains("Yield strength: ") && steel.contains("(for information)"), "{steel}");
        // Only a laminate conducts otherwise through its thickness: a steel does not miss it.
        let through = fieldcraft_model::library::Property::ThroughConductivity.name();
        assert!(!steel.to_lowercase().contains(through) && of("FR-4").to_lowercase().contains(through), "{steel}");
        let air = of("air");
        assert!(air.contains("Viscosity") && !air.contains("Young") && !air.contains("strength"), "{air}");
    }
}
