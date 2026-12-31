//! A command's form drawn from its parameter schema ([`fieldcraft_engine::schema`]): typed fields
//! with units, drop-downs of the model's items, groups and one-of variants. The form edits the
//! command's JSON parameters in place; it never builds anything the command does not take.

use std::collections::{BTreeMap, BTreeSet};

use egui::{Id, RichText, Ui};
use fieldcraft_engine::schema::{self, Collection, Field, Kind, MAX_DEPTH, MAX_ROWS, join};
use fieldcraft_model::DisplaySystem;
use fieldcraft_model::units::{DENSITY_RANGE, Quantity, Unit, check_magnitude, choices};
use serde_json::{Map, Value, json};

use crate::fields::{self, NumberEdit, Style};
use crate::theme::Tokens;
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;

/// The label column: as wide as the form's longest label, at least this…
const LABEL_MIN: f32 = 72.0;
/// …and at most this share of the form's width; longer labels wrap.
const LABEL_SHARE: f32 = 0.45;
/// The narrowest field.
const FIELD_MIN: f32 = 48.0;
/// Indentation of a group's fields.
const INDENT: f32 = 10.0;

/// The `ui` data key of the ids a `field` choice is limited to (a contour's fields, set by the form's card).
pub const FIELD_CHOICES: &str = "fc_form_field_choices";

/// What the form reads beside the parameters.
pub struct Context<'a> {
    /// The display system: the numbers' units.
    pub units: &'a DisplaySystem,
    /// The names of a collection's items.
    pub names: &'a dyn Fn(Collection) -> Vec<String>,
    /// A salt for the widget ids: the open form (its command and the opening), so no widget
    /// state is shared with another form.
    pub salt: Id,
    /// The fields the user has edited: their problems show beside them; the others wait.
    pub touched: &'a BTreeSet<String>,
    /// OK was tried: every problem shows.
    pub attempted: bool,
    /// The command refused a parameter: its path and the problem as the form phrases it, shown
    /// beside the field.
    pub refused: Option<(&'a str, &'a str)>,
    /// What is missing or wrong in the parameters ([`messages`]).
    pub problems: &'a [(String, String)],
    /// The nodes and the elements picked in the viewport, for a label list's Use selection.
    pub picked: Picked,
    /// The view's selection, for a topology name's Pick ([`crate::selection::topology_name`]).
    pub selection: Option<&'a crate::selection::Selection>,
    /// Whether a [`Kind::Path`] field shows a `Browse…` button beside its text box: `None` keeps
    /// a plain text box, `Some(true)` enables the button, `Some(false)` shows it disabled.
    pub browse_path: Option<bool>,
    /// Whether reference fields with an empty collection may show a "Create …" button.
    pub allow_create: bool,
    /// Top-level fields the card draws in its own way (the picks, a row of options): the form
    /// skips them.
    pub hidden: &'a [&'a str],
    /// Optional groups a row of options already chose (a local size's Box or Sphere region):
    /// drawn as their fields alone, without the checkbox that would turn them off.
    pub chosen: &'a [&'a str],
}

/// The mesh labels picked in the viewport.
#[derive(Clone, Debug, Default)]
pub struct Picked {
    pub nodes: Vec<u64>,
    pub elements: Vec<u64>,
    /// Element faces: (element, local face).
    pub faces: Vec<(u64, u64)>,
}

/// What a frame of the form did.
#[derive(Debug, Default)]
pub struct Outcome {
    pub changed: bool,
    /// Fields whose typed text is not a value yet (OK waits for them).
    pub invalid: usize,
    /// A reference field's "Create …" was clicked: the collection to add to and the field's path.
    pub create: Option<(Collection, String)>,
    /// A path field's `Browse…` button was clicked: the field's path (for example `"path"`).
    pub browse: Option<String>,
    /// The paths of the fields edited this frame.
    pub touched: Vec<String>,
    /// The body whose row in a list of bodies is under the pointer (the viewport highlights it).
    pub hover_body: Option<String>,
    /// Values a widget could not show (a script's value of another shape), worded read-only.
    #[cfg(test)]
    pub unshown: usize,
}

struct Form<'a> {
    cx: &'a Context<'a>,
    style: Style,
    /// Each field's problem, by path, phrased with its label ([`messages`]).
    problems: BTreeMap<String, String>,
    names: BTreeMap<&'static str, Vec<String>>,
    /// The objects being drawn, outermost first: each one's fields, and its value as its drawing
    /// began. A topology name finds its body in the innermost one with its body field
    /// ([`Form::body_of`]), wherever the name itself is drawn (a list element, a row).
    scopes: Vec<(&'static [Field], Map<String, Value>)>,
    /// The body field and the body a Pick took for a topology name whose form named none: the
    /// innermost object with that field writes it as its drawing ends ([`Form::fields`]).
    picked_body: Option<(&'static str, String)>,
    out: Outcome,
}

/// The body a [`Kind::Topology`] name belongs to ([`Form::body_of`]).
enum Body {
    /// The form has no field for it: Pick takes the entity of any body.
    Any,
    /// Its field (this key) is empty: Pick takes the entity of any body and fills the field.
    Unset(&'static str),
    /// Pick takes only an entity of this body.
    Named(String),
}

/// The form's look; `label_width` is the label column ([`label_column`]).
pub fn style(t: &Tokens, label_width: f32) -> Style {
    Style { label_width, dim: t.text_dim, error: t.error, required: t.accent_ink }
}

/// The label column of `fields` in a form `width` wide: [`LABEL_SHARE`] of the width (at least
/// [`LABEL_MIN`]), the same in every form so the fields do not move from form to form. Labels
/// longer than that wrap; the column widens only when one would need more than
/// [`fields::LABEL_LINES`] lines, as long as a field keeps [`FIELD_MIN`].
pub fn label_column(ui: &Ui, fields: &[Field], units: &DisplaySystem, width: f32) -> f32 {
    let share = (width * LABEL_SHARE).max(LABEL_MIN);
    let most = (width - FIELD_MIN - ui.spacing().item_spacing.x).max(share);
    let mut column = share;
    each_label(fields, units, 0, &mut |label, required, help| {
        let one_line = fields::label_width(ui, label, required, help);
        let need = if one_line <= share { one_line } else { wrapped_width(ui, label, required, help, share, one_line.min(most)) };
        column = column.max(need);
    });
    column.min(most)
}

/// The narrowest column in `lo..=hi` that shows `label` whole on [`fields::LABEL_LINES`] lines.
fn wrapped_width(ui: &Ui, label: &str, required: bool, help: bool, mut lo: f32, mut hi: f32) -> f32 {
    let marks = fields::marks_width(required, help);
    let fits = |column: f32| !fields::label_galley(ui, label, egui::Color32::PLACEHOLDER, column - marks).elided;
    if fits(lo) {
        return lo;
    }
    // Bisection to a point.
    for _ in 0..12 {
        if hi - lo < 1.0 {
            break;
        }
        let mid = (lo + hi) / 2.0;
        if fits(mid) { hi = mid } else { lo = mid }
    }
    hi.ceil()
}

/// Narrowest box of a vector component on a shared line: wide enough for `-12000.5`.
const VECTOR_MIN: f32 = 64.0;

/// The quantity of a `model.units` override field (`overrides/density`), whose value is a unit.
fn override_quantity(path: &str) -> Option<Quantity> {
    path.strip_prefix("overrides/").and_then(Quantity::from_name)
}

/// A value typed with its own unit (`7850 kg/m³`), of quantity `q`, in the unit `into` its field
/// shows; `None` when the text is not a value of `q` with a unit it takes.
fn typed_value(text: &str, q: Quantity, into: &Unit, display: &DisplaySystem) -> Option<f64> {
    q.express(q.parse(text, display).ok()?, into).ok()
}

/// The option of a unit override that keeps the system's unit.
const SYSTEM_UNIT: &str = "System's";

/// A definition's name field (`name`, `new_name`), whose text must be a deck-safe name.
fn is_name(f: &Field) -> bool {
    matches!(f.kind, Kind::Text) && matches!(f.key, "name" | "new_name")
}

/// The share of a row a drop-down per item gives the item's name: the shorter part, as cell
/// names are, so the choice's longer words show.
const NAME_SHARE: f32 = 0.4;

/// A field's width: the rest of its row, so every field of a form ends at one edge.
fn fill(ui: &Ui) -> f32 {
    ui.available_width().max(FIELD_MIN)
}

/// Each row label of `fields` (nested too): its text, whether it is required and has help.
fn each_label(fields: &[Field], units: &DisplaySystem, depth: usize, out: &mut dyn FnMut(&str, bool, bool)) {
    if depth > MAX_DEPTH {
        return;
    }
    for f in fields {
        let help = !f.help_text(units).is_empty();
        match f.kind {
            Kind::Variants { variants, .. } => {
                // A flattened variant's row is the field's own; a keyed one's is "Type".
                if f.key.is_empty() {
                    out(f.label, f.required, help);
                } else {
                    out("Type", true, help);
                }
                for v in variants {
                    each_label(v.fields, units, depth + 1, out);
                }
            }
            Kind::Group(inner) | Kind::Rows { fields: inner, .. } => each_label(inner, units, depth + 1, out),
            // Each element's row is the item's own.
            Kind::List { item, .. } => each_label(std::slice::from_ref(item), units, depth + 1, out),
            // Its heading, then each entry's: the item's own row.
            Kind::RefMap { item, .. } => {
                out(f.label, f.required, help);
                each_label(std::slice::from_ref(item), units, depth + 1, out);
            }
            // Its heading, then each entry's row.
            Kind::Seq(items) => {
                out(f.label, f.required, help);
                each_label(items, units, depth + 1, out);
            }
            // The choice's row, then the chosen side's.
            Kind::NameOrValue { name, value } => {
                out(f.label, f.required, help);
                each_label(&[*name, *value], units, depth + 1, out);
            }
            _ => out(f.label, f.required, help),
        }
    }
}

/// Draw `fields` editing `params` (an object).
pub fn show(ui: &mut Ui, t: &Tokens, cx: &Context, fields: &'static [Field], params: &mut Map<String, Value>) -> Outcome {
    let problems = cx.problems.iter().cloned().collect();
    let label_width = label_column(ui, fields, cx.units, ui.available_width());
    let mut f =
        Form { cx, style: style(t, label_width), problems, names: BTreeMap::new(), scopes: Vec::new(), picked_body: None, out: Outcome::default() };
    ui.spacing_mut().item_spacing.y = 3.0;
    f.fields(ui, fields, fields, params, "", 0);
    f.out
}

impl Form<'_> {
    /// The problem with the field at `path`, under it: the command's refusal at once, the
    /// form's own once the field was edited or OK was tried.
    fn problem_note(&self, ui: &mut Ui, path: &str) {
        let message = match self.cx.refused {
            Some((key, message)) if key == path => Some(message.to_string()),
            _ => self.problems.get(path).filter(|_| self.cx.attempted || self.cx.touched.contains(path)).cloned(),
        };
        if let Some(message) = message {
            fields::note(ui, &self.style, &message, self.style.error);
        }
    }

    /// Whether `f`, at `prefix`, is a top-level field the card draws itself ([`Context::hidden`]).
    fn hidden(&self, f: &Field, prefix: &str) -> bool {
        prefix.is_empty() && self.cx.hidden.contains(&f.key)
    }

    fn touch(&mut self, path: &str) {
        self.out.changed = true;
        self.out.touched.push(path.to_string());
    }

    fn id(&self, path: &str) -> Id {
        widget_id(self.cx.salt, path)
    }

    /// A value its widget cannot show (a script's value of another shape): worded read-only, and
    /// Reset, which clears it (`Null`: the field's default).
    fn unshown(&mut self, ui: &mut Ui, value: &Value) -> Option<Value> {
        #[cfg(test)]
        {
            self.out.unshown += 1;
        }
        let k = solidcraft_theme::Tokens::get();
        let words = crate::context::value_text(value);
        let reset = ui
            .horizontal_wrapped(|ui| {
                ui.label(RichText::new(words).size(k.font_caption).color(self.style.dim))
                    .backing_on_hover_text("A value of another shape (from a script); Reset starts the field again");
                kit::button(ui, "Reset", kit::Button::Small).backing_on_hover_text("Clear it: the field takes its default").clicked()
            })
            .inner;
        reset.then_some(Value::Null)
    }

    /// `f`'s value `value` drawn by its own widget ([`Form::field`]) at `path`: how a field
    /// inside another (a side of a choice, an element of a list) is drawn. Returns its new value
    /// when edited (`Null`: removed).
    fn slot(&mut self, ui: &mut Ui, f: &Field, value: Option<&Value>, path: &str, depth: usize) -> Option<Value> {
        let element = Field { key: "", ..*f };
        let mut slot: Map<String, Value> = value.map(|v| (String::new(), v.clone())).into_iter().collect();
        let before = self.out.changed;
        self.out.changed = false;
        self.field(ui, &element, &mut slot, path, depth + 1);
        let changed = self.out.changed;
        self.out.changed |= before;
        changed.then(|| slot.remove("").unwrap_or(Value::Null))
    }

    fn names(&mut self, c: Collection) -> &[String] {
        self.names.entry(c.label()).or_insert_with(|| (self.cx.names)(c))
    }

    /// The fields of one object. `common` are the fields beside a flattened variant (kept when it
    /// switches). A body a Pick took for a topology name drawn within, whose body field is one of
    /// `fields`, is written once they are drawn.
    fn fields(&mut self, ui: &mut Ui, fields: &'static [Field], common: &[Field], obj: &mut Map<String, Value>, prefix: &str, depth: usize) {
        if depth > MAX_DEPTH {
            return;
        }
        self.scopes.push((fields, obj.clone()));
        self.each_field(ui, fields, common, obj, prefix, depth);
        self.scopes.pop();
        if let Some((key, body)) = self.picked_body.take_if(|(key, _)| fields.iter().any(|f| f.key == *key)) {
            obj.insert(key.into(), json!(body));
            self.touch(&join(prefix, key));
        }
    }

    fn each_field(&mut self, ui: &mut Ui, fields: &'static [Field], common: &[Field], obj: &mut Map<String, Value>, prefix: &str, depth: usize) {
        for f in fields {
            if let Kind::Variants { tag, variants } = f.kind
                && f.key.is_empty()
            {
                let current = obj.get(tag).and_then(Value::as_str).map(str::to_string);
                let path = join(prefix, tag);
                if let Some(t) = self.variant_choice(ui, f, variants, current.as_deref(), &path) {
                    *obj = schema::switch_variant(f, common, obj, &t);
                    self.touch(&path);
                }
                self.problem_note(ui, &path);
                if let Some(v) = obj.get(tag).and_then(Value::as_str).and_then(|t| f.kind.variant(t)) {
                    self.fields(ui, v.fields, common, obj, prefix, depth + 1);
                }
                continue;
            }
            if (addable(f) && !present(obj, f)) || self.hidden(f, prefix) {
                continue;
            }
            if !f.one_of.is_empty() {
                // The group draws once, where its first shown member sits.
                let first = fields.iter().find(|g| g.one_of == f.one_of && !self.hidden(g, prefix));
                if first.is_some_and(|g| std::ptr::eq(g, f)) {
                    self.one_of(ui, fields, f.one_of, obj, prefix, depth);
                }
                continue;
            }
            self.field(ui, f, obj, prefix, depth);
        }
        self.add_links(ui, fields, obj, prefix);
    }

    /// The exactly-one-of group `row` of `fields` ([`Field::one_of`]): a row of options under
    /// `row`, one per member, then the chosen member's own row (none for a flag: its option says
    /// it). Choosing another removes the other members' values, and turns a flag on.
    fn one_of(&mut self, ui: &mut Ui, fields: &'static [Field], row: &'static str, obj: &mut Map<String, Value>, prefix: &str, depth: usize) {
        let members: Vec<&'static Field> = fields.iter().filter(|g| g.one_of == row && !self.hidden(g, prefix)).collect();
        let Some(first) = members.first() else { return };
        let path = join(prefix, first.key);
        let index = chosen_member(ui, self.id(&path), &members, obj);
        let labels: Vec<&str> = members.iter().map(|m| m.label).collect();
        let Some(selected) = labels.get(index).copied() else { return };
        let clicked = match options_fit(ui, row, &labels, index, &path) {
            Some(clicked) => clicked,
            None => {
                let id = self.id(&path).with("one_of_combo");
                let style = self.style;
                fields::row(ui, &style, row, false, "", |ui| fields::combo(ui, id, selected, &labels, fill(ui))).filter(|i| *i != index)
            }
        };
        if let Some(picked) = clicked.and_then(|i| members.get(i)) {
            for m in members.iter().filter(|m| m.key != picked.key) {
                if obj.remove(m.key).is_some() {
                    self.touch(&join(prefix, m.key));
                }
            }
            if matches!(picked.kind, Kind::Bool) {
                obj.insert(picked.key.into(), json!(true));
            }
            let kept = self.id(&path).with("one_of");
            ui.data_mut(|d| d.insert_temp(kept, picked.key.to_string()));
            self.touch(&join(prefix, picked.key));
        }
        let Some(shown) = members.get(clicked.unwrap_or(index)) else { return };
        if matches!(shown.kind, Kind::Bool) {
            self.problem_note(ui, &join(prefix, shown.key));
        } else {
            self.field(ui, shown, obj, prefix, depth);
        }
    }

    /// One "+ Add <word>" link per word of `fields`' absent [`addable`] groups, in schema order:
    /// its kit menu lists them, and the one picked is added prefilled.
    fn add_links(&mut self, ui: &mut Ui, fields: &'static [Field], obj: &mut Map<String, Value>, prefix: &str) {
        let absent: Vec<&'static Field> = fields.iter().filter(|f| addable(f) && !present(obj, f) && !self.hidden(f, prefix)).collect();
        let mut words: Vec<&'static str> = Vec::new();
        for f in &absent {
            if !words.contains(&f.adds) {
                words.push(f.adds);
            }
        }
        for word in words {
            let id = self.id(prefix).with(("adds", word));
            let link = kit::button(ui, format!("+ Add {word}"), kit::Button::Ghost);
            let opened = link.clicked();
            if !opened && !ui.data(|d| d.get_temp::<bool>(id)).unwrap_or(false) {
                continue;
            }
            let items: Vec<kit::Item> = absent
                .iter()
                .filter(|f| f.adds == word)
                .map(|f| kit::Item { tip: (!f.help.is_empty()).then(|| f.help.to_string()), ..kit::Item::action(f.key, f.label, "") })
                .collect();
            let out = kit::Menu::popup(ui.ctx(), id, kit::MenuAnchor::Rect(link.rect), &items, opened);
            ui.data_mut(|d| d.insert_temp(id, !(out.close || out.picked.is_some())));
            if let Some(f) = out.picked.and_then(|item| absent.iter().find(|f| f.key == item.id)) {
                self.add(f, obj, &join(prefix, f.key));
            }
        }
    }

    /// Optional group `f` added to `obj`, prefilled.
    fn add(&mut self, f: &Field, obj: &mut Map<String, Value>, path: &str) {
        let filled = schema::prefill(&[Field { required: true, ..*f }], &json!({}));
        let start = filled.get(f.key).cloned().unwrap_or_else(|| if matches!(f.kind, Kind::Rows { .. }) { json!([]) } else { json!({}) });
        obj.insert(f.key.into(), start);
        self.touch(path);
    }

    /// A Type row: the variants as a row of options when they fit, else a drop-down. Returns the
    /// tag picked.
    fn variant_choice(&mut self, ui: &mut Ui, f: &Field, variants: &[schema::Variant], current: Option<&str>, path: &str) -> Option<String> {
        let selected = variants.iter().find(|v| Some(v.tag) == current).map_or(current.unwrap_or("—"), |v| v.label);
        let labels: Vec<&str> = variants.iter().map(|v| v.label).collect();
        let row = labels.iter().position(|l| *l == selected).and_then(|index| options_fit(ui, f.label, &labels, index, path));
        let picked = match row {
            Some(picked) => picked,
            None => {
                let id = self.id(path);
                let help = f.help_text(self.cx.units);
                fields::row(ui, &self.style, f.label, f.required, &help, |ui| fields::combo(ui, id, selected, &labels, fill(ui)))
            }
        };
        picked.and_then(|i| variants.get(i)).map(|v| v.tag.to_string()).filter(|t| Some(t.as_str()) != current)
    }

    /// A one-of choice as a row of options when they fit ([`options_fit`]), and an element order
    /// (1 or 2) as Linear or Quadratic: `Some` with the value picked, if any; `None` for another
    /// field, or options too wide for a row (a drop-down then).
    fn choice_row(&mut self, ui: &mut Ui, f: &Field, value: Option<&Value>, path: &str) -> Option<Option<Value>> {
        match f.kind {
            // A result field's choices follow the result: its drop-down.
            Kind::Choice(options) if f.key != "field" => {
                let (selected, labels) = choice_rows(f, options, value.and_then(Value::as_str));
                let index = labels.iter().position(|l| *l == selected)?;
                let clicked = options_fit(ui, f.label, &labels, index, path)?;
                Some(clicked.map(|i| options.get(i).map_or(Value::Null, |(v, _)| json!(v))))
            }
            Kind::Integer { min: 1, max: 2 } if f.key == "order" => {
                let index = usize::from(value.and_then(Value::as_i64) == Some(2));
                let clicked = options_fit(ui, f.label, &["Linear", "Quadratic"], index, path)?;
                Some(clicked.map(|i| json!(i + 1)))
            }
            _ => None,
        }
    }

    fn field(&mut self, ui: &mut Ui, f: &Field, obj: &mut Map<String, Value>, prefix: &str, depth: usize) {
        let path = join(prefix, f.key);
        match f.kind {
            Kind::Group(_) | Kind::Variants { .. } | Kind::Rows { .. } => self.section(ui, f, obj, &path, depth),
            Kind::NameOr { name, object, fields } => self.name_or(ui, f, name, object, fields, obj, &path, depth),
            Kind::List { item, max, .. } => self.list(ui, f, item, max, obj, &path, depth),
            Kind::RefMap { collection, item, max } => self.reference_map(ui, f, collection, item, max, obj, &path, depth),
            Kind::Seq(items) => self.seq(ui, f, items, obj, &path, depth),
            Kind::NameOrValue { name, value } => self.name_or_value(ui, f, name, value, obj, &path, depth),
            Kind::Topology { entity, body_key } => self.topology(ui, f, entity, body_key, obj, &path),
            _ => {
                let value = obj.get(f.key).cloned();
                // The object holding a number whose quantity depends on its siblings (a
                // rotational spring's stiffness, a rotational DOF's displacement): its unit and
                // typed values follow them, as the engine reads them (`Dim::resolve`).
                let parent = f.dim().filter(|d| d.quantity().is_none() && *d != schema::Dim::None).map(|_| Value::Object(obj.clone()));
                let style = self.style;
                let help = f.help_text_in(self.cx.units, parent.as_ref());
                let new = match self.choice_row(ui, f, value.as_ref(), &path) {
                    Some(picked) => picked,
                    None if stacked(ui, f, style.label_width) => {
                        let k = solidcraft_theme::Tokens::get();
                        let title = if f.required { format!("{} *", f.label) } else { f.label.to_string() };
                        let label = ui.label(RichText::new(title).size(k.font_small).color(k.text_dim));
                        if !help.is_empty() {
                            label.backing_on_hover_text(&help);
                        }
                        self.scalar(ui, f, value.as_ref(), &path, parent.as_ref())
                    }
                    None => fields::pictured_row(ui, &style, f.label, f.required, &help, f.picture, |ui| {
                        self.scalar(ui, f, value.as_ref(), &path, parent.as_ref())
                    }),
                };
                if let Some(new) = new {
                    match new {
                        Value::Null => obj.remove(f.key),
                        v => obj.insert(f.key.into(), v),
                    };
                    self.touch(&path);
                }
                if is_name(f) && ui.data(|d| d.get_temp::<bool>(self.id(&path).with("spaced"))).unwrap_or(false) {
                    fields::note(ui, &self.style, "Spaces become _ (names go into solver decks).", self.style.dim);
                }
                if let Some(note) = f.note(obj.get(f.key).and_then(Value::as_str)) {
                    fields::note(ui, &self.style, note, self.style.dim);
                }
                self.magnitude_note(ui, f, obj.get(f.key));
                if let Kind::Either(options) = f.kind {
                    self.either_value(ui, f, options, obj, &path);
                }
            }
        }
        self.problem_note(ui, &path);
    }

    /// A one-row field; returns its new value (`Null` removes it). `parent` is the object holding
    /// it, for a number whose quantity depends on its siblings.
    fn scalar(&mut self, ui: &mut Ui, f: &Field, value: Option<&Value>, path: &str, parent: Option<&Value>) -> Option<Value> {
        let id = self.id(path);
        match f.kind {
            Kind::Number { .. } => self.number_with_unit(ui, id, value, f, parent),
            Kind::Integer { .. } => self.number(ui, id, value, f.hint, true, fill(ui), None),
            Kind::Text if override_quantity(path).is_some() => self.unit_override(ui, id, value, path),
            Kind::Text | Kind::Path { .. } | Kind::Topology { .. } => {
                let mut text = value.and_then(Value::as_str).unwrap_or_default().to_string();
                let clear = f.clearable && kit::button(ui, "Clear", kit::Button::Small).clicked();
                let hint = if f.clearable && value.and_then(Value::as_str) == Some("") { "None" } else { f.hint };
                let browse_enabled = matches!(f.kind, Kind::Path { .. }).then_some(self.cx.browse_path).flatten();
                let width = match browse_enabled {
                    Some(_) => {
                        let stroke = ui.style().visuals.widgets.inactive.bg_stroke.width.max(1.0);
                        let button = kit::ContentWidth::button(ui, "Browse…") + 2.0 * stroke + ui.spacing().item_spacing.x;
                        (fill(ui) - button).max(FIELD_MIN)
                    }
                    None => fill(ui),
                };
                let changed = fields::text(ui, id, &mut text, hint, width);
                if let Some(enabled) = browse_enabled
                    && kit::button(ui, "Browse…", kit::Button::Enabled(enabled))
                        .backing_on_hover_text("Choose a file")
                        .backing_on_disabled_hover_text("File chooser is not available")
                        .clicked()
                {
                    self.out.browse = Some(path.to_string());
                }
                if clear {
                    return Some(json!(""));
                }
                // Definition names go into solver decks, which take no spaces: a typed space
                // becomes `_`, and the field says so.
                if changed && is_name(f) && text.contains(' ') {
                    text = text.replace(' ', "_");
                    ui.data_mut(|d| d.insert_temp(id.with("spaced"), true));
                }
                changed.then(|| if text.is_empty() && !f.required && !f.clearable { Value::Null } else { json!(text) })
            }
            Kind::Bool => {
                // An unset key runs with the field's default, so the box shows that.
                let mut on = value.and_then(Value::as_bool).unwrap_or(f.default == Some("true"));
                let r = kit::checkbox(ui, "", &mut on);
                if !f.hint.is_empty() {
                    r.clone().backing_on_hover_text(f.hint);
                }
                r.changed().then(|| json!(on))
            }
            Kind::Choice(options) => {
                let current = value.and_then(Value::as_str);
                let limited: Vec<(&str, &str)>;
                let offered: Option<Vec<String>> = ui.data(|d| d.get_temp(Id::unique(FIELD_CHOICES)));
                let options = match offered.filter(|_| f.key == "field") {
                    Some(ids) => {
                        limited = options.iter().filter(|(v, _)| ids.iter().any(|i| i == v)).copied().collect();
                        limited.as_slice()
                    }
                    None => options,
                };
                let (selected, labels) = choice_rows(f, options, current);
                fields::combo(ui, id, selected, &labels, fill(ui)).map(|i| options.get(i).map_or(Value::Null, |(v, _)| json!(v)))
            }
            Kind::Vector { labels, nullable, .. } => self.vector(ui, id, value, f, labels, nullable, None),
            Kind::Tuple { labels, whole, .. } => self.tuple(ui, id, value, labels, whole),
            Kind::Ref(c) => self.reference(ui, id, path, value, c, f),
            Kind::RefList(c) => self.reference_list(ui, path, value, c),
            Kind::RefChoices(c, options) => self.reference_choices(ui, id, value, c, options),
            Kind::RefText(c) => self.reference_text(ui, id, value, c, f.hint),
            Kind::Either(options) => {
                let key = match value {
                    Some(Value::String(s)) => Some(s.as_str()),
                    Some(Value::Object(o)) => o.keys().next().map(String::as_str),
                    _ => None,
                };
                let selected = options.iter().find(|o| Some(o.key) == key).map_or(if f.hint.is_empty() { "—" } else { f.hint }, |o| o.label);
                let mut labels: Vec<&str> = options.iter().map(|o| o.label).collect();
                if !f.required {
                    labels.push("(none)");
                }
                fields::combo(ui, id, selected, &labels, fill(ui)).and_then(|i| match options.get(i) {
                    Some(o) if Some(o.key) == key => None,
                    Some(o) if matches!(o.kind, Kind::Unit) => Some(json!(o.key)),
                    Some(o) => Some(json!({o.key: schema::prefill(&[*o], &json!({})).get(o.key).cloned().unwrap_or(Value::Null)})),
                    None => Some(Value::Null),
                })
            }
            Kind::Labels(of) => self.labels(ui, id, value, f, of),
            Kind::Sides(side) => self.sides(ui, id, value, side, f.hint),
            Kind::Points { columns, max, .. } => self.points(ui, id, value, f, columns, max),
            Kind::Multi(options) => self.multi(ui, value, options),
            Kind::NumberOrAuto { .. } => self.number_or_auto(ui, id, value, f),
            Kind::PerAxis { labels, .. } => self.per_axis(ui, id, value, f, labels),
            // Drawn by `field` over rows of their own, never as one row.
            Kind::Unit
            | Kind::Group(_)
            | Kind::Variants { .. }
            | Kind::Rows { .. }
            | Kind::NameOr { .. }
            | Kind::List { .. }
            | Kind::RefMap { .. }
            | Kind::Seq(_)
            | Kind::NameOrValue { .. } => None,
        }
    }

    /// A unit override of `model.units` (`overrides/density`): a drop-down of the units its
    /// quantity is offered in ([`choices`]) after the system's own, which is no override (#1592).
    /// A unit typed elsewhere that the list lacks stays listed.
    fn unit_override(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, path: &str) -> Option<Value> {
        let q = override_quantity(path)?;
        let current = value.and_then(Value::as_str).filter(|u| !u.is_empty());
        let mut units: Vec<&str> = choices(q);
        if let Some(c) = current.filter(|c| !units.contains(c)) {
            units.push(c);
        }
        let labels: Vec<&str> = std::iter::once(SYSTEM_UNIT).chain(units.iter().copied()).collect();
        let selected = current.unwrap_or(SYSTEM_UNIT);
        let picked = fields::combo(ui, id, selected, &labels, fill(ui))?;
        let next = picked.checked_sub(1).and_then(|i| units.get(i)).map_or(Value::Null, |u| json!(u));
        (next.as_str() != current).then_some(next)
    }

    /// The chosen option's value of an [`Kind::Either`] field, on its own row.
    fn either_value(&mut self, ui: &mut Ui, f: &Field, options: &[Field], obj: &mut Map<String, Value>, path: &str) {
        let Some(Value::Object(inner)) = obj.get(f.key).cloned() else { return };
        let Some((key, value)) = inner.into_iter().next() else { return };
        let Some(option) = options.iter().find(|o| o.key == key) else { return };
        let sub = join(path, &key);
        if let Some(new) = self.slot(ui, option, Some(&value), &sub, 0) {
            obj.insert(f.key.into(), json!({key: new}));
            self.touch(path);
        }
    }

    fn number(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, hint: &str, integer: bool, width: f32, unit: Option<&str>) -> Option<Value> {
        let current = value.and_then(Value::as_f64);
        if let Some(v) = value.filter(|v| !v.is_null() && current.is_none()) {
            return self.unshown(ui, v);
        }
        match fields::number(ui, id, current, hint, integer, width, unit) {
            NumberEdit::Set(Some(x)) if integer => Some(json!(x as i64)),
            NumberEdit::Set(Some(x)) => Some(json!(x)),
            NumberEdit::Set(None) => Some(Value::Null),
            NumberEdit::Invalid => {
                self.out.invalid += 1;
                None
            }
            NumberEdit::Unchanged => None,
        }
    }

    /// A number field `f` of a quantity: shown with its unit, and taking a value typed with
    /// another unit of the quantity (`7850 kg/m³`, `0.3 in`), which is converted (#1592). The
    /// quantity and unit of a dependent dimension come from `parent`, the object holding it.
    fn number_with_unit(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, f: &Field, parent: Option<&Value>) -> Option<Value> {
        let unit = f.dim().and_then(|d| d.unit_in(self.cx.units, parent));
        let current = value.and_then(Value::as_f64);
        if let Some(v) = value.filter(|v| !v.is_null() && current.is_none()) {
            return self.unshown(ui, v);
        }
        let quantity = f.dim().and_then(|d| d.resolve(parent, 0));
        let units = self.cx.units;
        let shown_in = unit.as_deref().and_then(|u| Unit::parse(u).ok());
        let typed = |text: &str| -> Option<f64> { typed_value(text, quantity?, shown_in.as_ref()?, units) };
        match fields::number_typed(ui, id, current, f.hint, false, fill(ui), unit.as_deref(), &typed) {
            NumberEdit::Set(Some(x)) => Some(json!(x)),
            NumberEdit::Set(None) => Some(Value::Null),
            NumberEdit::Invalid => {
                self.out.invalid += 1;
                None
            }
            NumberEdit::Unchanged => None,
        }
    }

    /// A warning under a density field whose value no material has (`units::check_magnitude`):
    /// most often a number typed in another unit than the field's, such as kg/m³ in t/mm³ (#1592).
    fn magnitude_note(&self, ui: &mut Ui, f: &Field, value: Option<&Value>) {
        if !matches!(f.kind, Kind::Number { dim: schema::Dim::Density, .. }) {
            return;
        }
        let Some(si) = value.and_then(Value::as_f64).and_then(|v| self.cx.units.to_si(Quantity::Density, v).ok()) else { return };
        if let Some(warning) = check_magnitude("Density", Quantity::Density, si, DENSITY_RANGE, self.cx.units) {
            fields::note(ui, &self.style, &warning, solidcraft_theme::Tokens::get().warning);
        }
    }

    /// A vector: one number per component, each after its caption (X, Y, Z or the field's own).
    /// The components of a vector, each with its own unit; with `cells`, all on one line at that
    /// width and without captions or units (a table row under its column headers, which have them).
    #[allow(clippy::too_many_arguments)]
    fn vector(
        &mut self,
        ui: &mut Ui,
        id: Id,
        value: Option<&Value>,
        f: &Field,
        labels: &[&str],
        nullable: bool,
        cells: Option<f32>,
    ) -> Option<Value> {
        let current: Vec<Value> = match value {
            Some(Value::Array(a)) if a.len() == labels.len() => a.clone(),
            Some(v) if !v.is_null() => return self.unshown(ui, v),
            // Empty slots show their placeholder (x, y, z), not a 0 nobody typed.
            _ => vec![Value::Null; labels.len()],
        };
        let mut next = current.clone();
        let mut changed = false;
        // Each component's own unit: a fan curve's flow and pressure, a motion's angles. A table's are in its headings.
        let units: Vec<Option<String>> = (0..labels.len()).map(|i| f.dim().and_then(|d| d.unit_at(self.cx.units, None, i))).collect();
        // Up to three components share a line when each still shows a value such as -12000
        // whole; otherwise each takes a line of its own.
        let gap = 3.0;
        let font = fields::label_font(ui);
        let caption_w = labels.iter().map(|l| crate::elide::width(ui, &caption(l), &font)).fold(0.0, f32::max) + 2.0 * gap;
        let room = fill(ui);
        let three = labels.len().clamp(1, 3);
        let (per_line, width) = match cells {
            Some(w) => (labels.len().max(1), w),
            None => {
                let per_line = if (room / three as f32 - caption_w) >= VECTOR_MIN { three } else { 1 };
                (per_line, (room / per_line as f32 - caption_w - 1.0).max(34.0))
            }
        };
        ui.vertical(|ui| {
            for chunk in (0..labels.len()).collect::<Vec<_>>().chunks(per_line) {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = gap;
                    for &i in chunk {
                        // The caption (or the table's column heading) names the component; the
                        // empty field repeats nothing.
                        if cells.is_none() {
                            fields::caption(ui, &self.style, &caption(labels.get(i).copied().unwrap_or("")));
                        }
                        let slot = current.get(i).cloned().unwrap_or(Value::Null);
                        let shown = (!slot.is_null()).then_some(&slot);
                        let unit = units.get(i).filter(|_| cells.is_none()).and_then(|u| u.as_deref());
                        if let Some(v) = self.number(ui, id.with(i), shown, "", false, width, unit) {
                            if let Some(n) = next.get_mut(i) {
                                *n = v;
                            }
                            changed = true;
                        }
                    }
                });
            }
        });
        // A vector left empty is not written until edited (a required one shows as missing).
        // The slots left empty of a vector that takes no blanks are 0.
        changed.then(|| Value::Array(next.into_iter().map(|x| if x.is_null() && !nullable { json!(0.0) } else { x }).collect()))
    }

    /// A number per label on one line, captioned; trailing empty slots are left out (a 2D
    /// block's divisions are the first two of three).
    fn tuple(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, labels: &[&str], whole: bool) -> Option<Value> {
        let mut slots: Vec<Value> = match value {
            None | Some(Value::Null) => Vec::new(),
            Some(Value::Array(a)) if a.len() <= labels.len() => a.clone(),
            Some(v) => return self.unshown(ui, v),
        };
        slots.resize(labels.len(), Value::Null);
        let gap = 3.0;
        let font = fields::label_font(ui);
        let caption_w = labels.iter().map(|l| crate::elide::width(ui, &caption(l), &font)).fold(0.0, f32::max) + 2.0 * gap;
        // All on one line when each still shows a value whole; otherwise one per line.
        let room = fill(ui);
        let n = labels.len().max(1);
        let per_line = if (room - gap * (n as f32 - 1.0)) / n as f32 - caption_w >= VECTOR_MIN { n } else { 1 };
        let width = ((room - gap * (per_line as f32 - 1.0)) / per_line as f32 - caption_w - 1.0).max(1.0);
        let mut changed = false;
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = gap;
            for (i, label) in labels.iter().enumerate() {
                if per_line == 1 && i > 0 {
                    ui.end_row();
                }
                fields::caption(ui, &self.style, &caption(label));
                let slot = slots.get(i).cloned().unwrap_or(Value::Null);
                let shown = (!slot.is_null()).then_some(&slot);
                if let Some(v) = self.number(ui, id.with(i), shown, "", whole, width, None) {
                    if let Some(s) = slots.get_mut(i) {
                        *s = v;
                    }
                    changed = true;
                }
            }
        });
        if !changed {
            return None;
        }
        while slots.last().is_some_and(Value::is_null) {
            slots.pop();
        }
        Some(if slots.is_empty() { Value::Null } else { Value::Array(slots) })
    }

    /// A drop-down of the collection's items; never free text. With none, the drop-down is
    /// greyed and a button opens the command that makes one ([`Outcome::create`]), unless the
    /// field names one that exists already ([`Field::existing`]).
    fn reference(&mut self, ui: &mut Ui, id: Id, path: &str, value: Option<&Value>, c: Collection, f: &Field) -> Option<Value> {
        let (hint, required) = (f.hint, f.required);
        let current = value.and_then(Value::as_str).filter(|n| !n.is_empty()).map(str::to_string);
        let names = self.names(c).to_vec();
        if names.is_empty() {
            ui.vertical(|ui| {
                let none = format!("No {} yet", plural(c.label()));
                ui.add_enabled_ui(false, |ui| fields::combo(ui, id, current.as_deref().unwrap_or(&none), &[], fill(ui)));
                if !f.existing {
                    self.create_button(ui, c, path);
                }
            });
            return None;
        }
        let empty = if hint.is_empty() { "—" } else { hint };
        let selected = current.clone().unwrap_or_else(|| empty.to_string());
        let mut labels: Vec<&str> = names.iter().map(String::as_str).collect();
        // Left unset, by what unset shows.
        if !required {
            labels.push(empty);
        }
        fields::combo(ui, id, &selected, &labels, fill(ui)).map(|i| names.get(i).map_or(Value::Null, |n| json!(n)))
    }

    fn reference_list(&mut self, ui: &mut Ui, path: &str, value: Option<&Value>, c: Collection) -> Option<Value> {
        let chosen: Vec<String> =
            value.and_then(Value::as_array).map(|a| a.iter().filter_map(Value::as_str).map(str::to_string).collect()).unwrap_or_default();
        let names = self.names(c).to_vec();
        let shown = names.get(..names.len().min(MAX_ROWS)).unwrap_or_default();
        let mut changed = None;
        let list = |picked: Vec<String>| if picked.is_empty() { Value::Null } else { json!(picked) };
        ui.vertical(|ui| {
            if names.is_empty() {
                ui.label(RichText::new(format!("No {} yet", plural(c.label()))).color(self.style.dim));
                self.create_button(ui, c, path);
            }
            // All, none and the others, for long lists.
            if shown.len() > 3 {
                ui.horizontal(|ui| {
                    if kit::button(ui, "All", kit::Button::Small).clicked() {
                        changed = Some(list(shown.to_vec()));
                    }
                    if kit::button(ui, "None", kit::Button::Small).clicked() {
                        changed = Some(Value::Null);
                    }
                    if kit::button(ui, "Invert", kit::Button::Small).backing_on_hover_text("Tick the unticked ones and untick the others").clicked() {
                        changed = Some(list(shown.iter().filter(|n| !chosen.contains(n)).cloned().collect()));
                    }
                });
            }
            for n in shown {
                let mut on = chosen.contains(n);
                let r = kit::checkbox(ui, n, &mut on);
                if r.hovered() && c == Collection::Body {
                    self.out.hover_body = Some(n.clone());
                }
                if r.changed() {
                    let mut next: Vec<String> = names.iter().filter(|m| if *m == n { on } else { chosen.contains(m) }).cloned().collect();
                    next.dedup();
                    changed = Some(list(next));
                }
            }
        });
        changed
    }

    /// A drop-down per item of `c` (its row hovered highlights a body), "(default)" leaving it
    /// out of the object.
    fn reference_choices(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, c: Collection, options: &[(&str, &str)]) -> Option<Value> {
        let current = value.and_then(Value::as_object).cloned().unwrap_or_default();
        let names = self.names(c).to_vec();
        let mut labels: Vec<&str> = options.iter().map(|(_, l)| *l).collect();
        labels.push("(default)");
        let mut changed = None;
        ui.vertical(|ui| {
            if names.is_empty() {
                ui.label(RichText::new(format!("No {} yet", plural(c.label()))).color(self.style.dim));
            }
            for (i, n) in names.iter().take(MAX_ROWS).enumerate() {
                let chosen = current.get(n).and_then(Value::as_str);
                let selected = options.iter().find(|(v, _)| Some(*v) == chosen).map_or("(default)", |(_, l)| *l);
                // At the form's width: the item's name, then its choice in the rest.
                let row = ui.horizontal(|ui| {
                    let width = (ui.available_width() * NAME_SHARE).max(FIELD_MIN);
                    ui.add_sized([width, ui.spacing().interact_size.y], egui::Label::new(n.as_str()).truncate());
                    fields::combo(ui, id.with(i), selected, &labels, fill(ui))
                });
                if row.response.contains_pointer() && c == Collection::Body {
                    self.out.hover_body = Some(n.clone());
                }
                if let Some(k) = row.inner {
                    let mut next = current.clone();
                    match options.get(k) {
                        Some((v, _)) => next.insert(n.clone(), json!(v)),
                        None => next.remove(n),
                    };
                    changed = Some(if next.is_empty() { Value::Null } else { Value::Object(next) });
                }
            }
        });
        changed
    }

    /// A text per item of `c`, each after the item's name; an empty text leaves the item out.
    fn reference_text(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, c: Collection, hint: &str) -> Option<Value> {
        let current = value.and_then(Value::as_object).cloned().unwrap_or_default();
        let names = self.names(c).to_vec();
        let mut changed = None;
        ui.vertical(|ui| {
            if names.is_empty() {
                ui.label(RichText::new(format!("No {} yet", plural(c.label()))).color(self.style.dim));
            }
            for (i, n) in names.iter().take(MAX_ROWS).enumerate() {
                let mut text = current.get(n).and_then(Value::as_str).unwrap_or_default().to_string();
                let row = ui.horizontal(|ui| {
                    let width = (ui.available_width() * 0.5).max(FIELD_MIN);
                    ui.add_sized([width, ui.spacing().interact_size.y], egui::Label::new(n.as_str()).truncate());
                    fields::text(ui, id.with(i), &mut text, hint, fill(ui))
                });
                if row.response.contains_pointer() && c == Collection::Body {
                    self.out.hover_body = Some(n.clone());
                }
                if row.inner {
                    let mut next = current.clone();
                    if text.is_empty() {
                        next.remove(n);
                    } else {
                        next.insert(n.clone(), json!(text));
                    }
                    changed = Some(if next.is_empty() { Value::Null } else { Value::Object(next) });
                }
            }
        });
        changed
    }

    /// A [`Kind::NameOr`] field: a choice between the name and the object, then the chosen one's
    /// field or fields. Switching starts the other form empty.
    #[allow(clippy::too_many_arguments)]
    fn name_or(
        &mut self,
        ui: &mut Ui,
        f: &Field,
        name: &'static Field,
        object: &str,
        fields: &'static [Field],
        obj: &mut Map<String, Value>,
        path: &str,
        depth: usize,
    ) {
        let is_object = matches!(obj.get(f.key), Some(Value::Object(_)));
        let id = self.id(path);
        let help = f.help_text(self.cx.units);
        let style = self.style;
        let labels = [name.label, object];
        let selected = if is_object { object } else { name.label };
        if let Some(i) = fields::row(ui, &style, f.label, f.required, &help, |ui| fields::combo(ui, id.with("form"), selected, &labels, fill(ui)))
            && (i == 1) != is_object
        {
            if i == 1 {
                obj.insert(f.key.into(), schema::prefill(fields, &json!({})));
            } else {
                obj.remove(f.key);
            }
            self.touch(path);
        }
        if is_object {
            ui.horizontal(|ui| {
                ui.add_space(INDENT);
                ui.vertical(|ui| {
                    if let Some(Value::Object(child)) = obj.get_mut(f.key) {
                        self.fields(ui, fields, fields, child, path, depth + 1);
                    }
                });
            });
        } else {
            let value = obj.get(f.key).cloned();
            if let Some(new) = self.slot(ui, name, value.as_ref(), path, depth) {
                match new {
                    Value::Null => obj.remove(f.key),
                    v => obj.insert(f.key.into(), v),
                };
                self.touch(path);
            }
        }
    }

    /// A [`Kind::List`]: its label, then a row per element (its number and a remove button, then
    /// the item's own widget), then Add while it holds fewer than `max`.
    #[allow(clippy::too_many_arguments)]
    fn list(&mut self, ui: &mut Ui, f: &Field, item: &Field, max: usize, obj: &mut Map<String, Value>, path: &str, depth: usize) {
        let mut list = match obj.get(f.key) {
            None | Some(Value::Null) => Vec::new(),
            Some(Value::Array(a)) if a.len() <= MAX_ROWS => a.clone(),
            Some(v) => {
                let (style, v) = (self.style, v.clone());
                if fields::row(ui, &style, f.label, f.required, &f.help_text(self.cx.units), |ui| self.unshown(ui, &v)).is_some() {
                    obj.remove(f.key);
                    self.touch(path);
                }
                return;
            }
        };
        let help = f.help_text(self.cx.units);
        let heading = ui.label(RichText::new(f.label).font(crate::theme::label_font(ui.ctx(), solidcraft_theme::Tokens::get().font_label)));
        if !help.is_empty() {
            heading.backing_on_hover_text(help);
        }
        let (mut changed, mut remove) = (false, None);
        ui.horizontal(|ui| {
            ui.add_space(INDENT);
            ui.vertical(|ui| {
                for (i, v) in list.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(format!("{}", i + 1)).color(self.style.dim));
                        if kit::button(ui, "×", kit::Button::Small).backing_on_hover_text("Remove").clicked() {
                            remove = Some(i);
                        }
                    });
                    // The item's key is unused: each element is drawn as the item at `path/i`.
                    if let Some(new) = self.slot(ui, item, Some(&*v), &format!("{path}/{i}"), depth) {
                        *v = new;
                        changed = true;
                    }
                }
                if list.len() < max.min(MAX_ROWS) && kit::button(ui, "+ Add", kit::Button::Small).clicked() {
                    let start = schema::prefill(&[Field { key: "v", required: true, ..*item }], &json!({}));
                    list.push(start.get("v").cloned().unwrap_or(Value::Null));
                    changed = true;
                }
            });
        });
        if let Some(i) = remove {
            list.remove(i);
            changed = true;
        }
        if changed {
            if list.is_empty() {
                obj.remove(f.key);
            } else {
                obj.insert(f.key.into(), Value::Array(list));
            }
            self.touch(path);
        }
    }

    /// A [`Kind::RefMap`]: its label, then a row per entry (the item's name, which a drop-down
    /// changes to another item not yet given, and a remove button, then the item's own widget),
    /// then Add (the first item not yet given) while there are fewer than `max` and items left.
    #[allow(clippy::too_many_arguments)]
    fn reference_map(
        &mut self,
        ui: &mut Ui,
        f: &Field,
        c: Collection,
        item: &Field,
        max: usize,
        obj: &mut Map<String, Value>,
        path: &str,
        depth: usize,
    ) {
        let mut map = match obj.get(f.key) {
            None | Some(Value::Null) => Map::new(),
            Some(Value::Object(o)) if o.len() <= MAX_ROWS => o.clone(),
            Some(v) => {
                let (style, v) = (self.style, v.clone());
                if fields::row(ui, &style, f.label, f.required, &f.help_text(self.cx.units), |ui| self.unshown(ui, &v)).is_some() {
                    obj.remove(f.key);
                    self.touch(path);
                }
                return;
            }
        };
        let help = f.help_text(self.cx.units);
        let heading = ui.label(RichText::new(f.label).font(crate::theme::label_font(ui.ctx(), solidcraft_theme::Tokens::get().font_label)));
        if !help.is_empty() {
            heading.backing_on_hover_text(help);
        }
        let names = self.names(c).to_vec();
        let id = self.id(path);
        let taken: Vec<String> = map.keys().cloned().collect();
        let (mut changed, mut remove, mut rename) = (false, None, None);
        ui.horizontal(|ui| {
            ui.add_space(INDENT);
            ui.vertical(|ui| {
                if names.is_empty() && map.is_empty() {
                    ui.label(RichText::new(format!("No {} yet", plural(c.label()))).color(self.style.dim));
                }
                for (i, (name, v)) in map.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        // The item's own name, then the items not given yet.
                        let offered: Vec<&str> = std::iter::once(name.as_str())
                            .chain(names.iter().map(String::as_str).filter(|n| !taken.iter().any(|t| t == n)))
                            .collect();
                        if let Some(k) = fields::combo(ui, id.with(i), name, &offered, fill(ui))
                            && let Some(&to) = offered.get(k)
                            && to != name
                        {
                            rename = Some((name.clone(), to.to_string()));
                        }
                        if kit::button(ui, "×", kit::Button::Small).backing_on_hover_text("Remove").clicked() {
                            remove = Some(name.clone());
                        }
                    });
                    // The item's key is unused: each entry is drawn as the item at `path/name`.
                    // An entry whose value is cleared (its table's last row removed) goes.
                    match self.slot(ui, item, Some(&*v), &format!("{path}/{name}"), depth) {
                        Some(Value::Null) => remove = Some(name.clone()),
                        Some(new) => {
                            *v = new;
                            changed = true;
                        }
                        None => {}
                    }
                }
                let next = names.iter().find(|n| !map.contains_key(n.as_str()));
                if map.len() < max.min(MAX_ROWS)
                    && let Some(n) = next
                    && kit::button(ui, "+ Add", kit::Button::Small).backing_on_hover_text(format!("Give {n} its own")).clicked()
                {
                    let start = schema::prefill(&[Field { key: "v", required: true, ..*item }], &json!({}));
                    map.insert(n.clone(), start.get("v").cloned().unwrap_or(Value::Null));
                    changed = true;
                }
            });
        });
        if let Some(n) = remove {
            map.remove(&n);
            changed = true;
        }
        if let Some((from, to)) = rename
            && let Some(v) = map.remove(&from)
        {
            map.insert(to, v);
            changed = true;
        }
        if changed {
            if map.is_empty() {
                obj.remove(f.key);
            } else {
                obj.insert(f.key.into(), Value::Object(map));
            }
            self.touch(path);
        }
    }

    /// A [`Kind::Seq`]: its label, then each entry's own widget, indented (a block face: its
    /// block, then the face). The list is written once every entry has a value; until then the
    /// entries given are kept with the form's widgets, and the field stays empty.
    #[allow(clippy::too_many_arguments)]
    fn seq(&mut self, ui: &mut Ui, f: &Field, items: &'static [Field], obj: &mut Map<String, Value>, path: &str, depth: usize) {
        let partial = self.cx.salt.with(("seq", path));
        let current = match obj.get(f.key) {
            None | Some(Value::Null) => {
                ui.data(|d| d.get_temp::<Vec<Value>>(partial)).filter(|p| p.len() == items.len()).unwrap_or_else(|| vec![Value::Null; items.len()])
            }
            Some(Value::Array(a)) if a.len() == items.len() => a.clone(),
            Some(v) => {
                let (style, v) = (self.style, v.clone());
                if fields::row(ui, &style, f.label, f.required, &f.help_text(self.cx.units), |ui| self.unshown(ui, &v)).is_some() {
                    obj.remove(f.key);
                    self.touch(path);
                }
                return;
            }
        };
        let help = f.help_text(self.cx.units);
        let heading = ui.label(RichText::new(f.label).font(crate::theme::label_font(ui.ctx(), solidcraft_theme::Tokens::get().font_label)));
        if !help.is_empty() {
            heading.backing_on_hover_text(help);
        }
        let mut next = current.clone();
        ui.horizontal(|ui| {
            ui.add_space(INDENT);
            ui.vertical(|ui| {
                for (i, (item, v)) in items.iter().zip(next.iter_mut()).enumerate() {
                    let shown = (!v.is_null()).then(|| v.clone());
                    if let Some(new) = self.slot(ui, item, shown.as_ref(), &format!("{path}/{i}"), depth) {
                        *v = new;
                    }
                }
            });
        });
        if next != current {
            let whole = next.iter().all(|v| !v.is_null());
            if whole {
                obj.insert(f.key.into(), Value::Array(next.clone()));
            } else {
                obj.remove(f.key);
            }
            ui.data_mut(|d| {
                if whole || next.iter().all(Value::is_null) {
                    d.remove::<Vec<Value>>(partial);
                } else {
                    d.insert_temp(partial, next);
                }
            });
            self.touch(path);
        }
    }

    /// A [`Kind::NameOrValue`]: a choice between the name and the value, then the chosen one's
    /// widget. A bare string is the name, anything else the value; an empty field keeps the side
    /// last chosen.
    #[allow(clippy::too_many_arguments)]
    fn name_or_value(&mut self, ui: &mut Ui, f: &Field, name: &Field, value: &Field, obj: &mut Map<String, Value>, path: &str, depth: usize) {
        let id = self.id(path);
        let current = obj.get(f.key).filter(|v| !v.is_null()).cloned();
        let on_value = match &current {
            Some(Value::String(_)) => false,
            Some(_) => true,
            // Not chosen yet: the side its default is on.
            None => ui.data(|d| d.get_temp::<bool>(id.with("value"))).unwrap_or(f.value_first),
        };
        let style = self.style;
        let help = f.help_text(self.cx.units);
        let labels = [name.label, value.label];
        let selected = if on_value { value.label } else { name.label };
        if let Some(i) = fields::row(ui, &style, f.label, f.required, &help, |ui| fields::combo(ui, id.with("side"), selected, &labels, fill(ui)))
            && (i == 1) != on_value
        {
            ui.data_mut(|d| d.insert_temp(id.with("value"), i == 1));
            match name.kind {
                // The one word there is needs no second choice; left out, the command would take its default instead.
                Kind::Choice([(only, _)]) if i == 0 => obj.insert(f.key.into(), json!(only)),
                _ => obj.remove(f.key),
            };
            self.touch(path);
            return;
        }
        let side = if on_value { value } else { name };
        if let Some(new) = self.slot(ui, side, current.as_ref(), path, depth) {
            match new {
                Value::Null => obj.remove(f.key),
                v => obj.insert(f.key.into(), v),
            };
            self.touch(path);
        }
    }

    /// The body a topology name's `body_key` field names: that field of the innermost object being
    /// drawn that has one, so a name drawn inside a list or a row takes its form's body.
    fn body_of(&self, body_key: &'static str) -> Body {
        if body_key.is_empty() {
            return Body::Any;
        }
        match self.scopes.iter().rev().find(|(fields, _)| fields.iter().any(|f| f.key == body_key)) {
            None => Body::Any,
            Some((_, obj)) => match obj.get(body_key).and_then(Value::as_str).filter(|b| !b.is_empty()) {
                Some(b) => Body::Named(b.to_string()),
                None => Body::Unset(body_key),
            },
        }
    }

    /// A [`Kind::Topology`] name: its text, and Pick, which takes the one selected face, edge or
    /// vertex ([`topology_pick`]) of its form's body ([`Form::body_of`]), and fills that body
    /// when it is empty. A disabled Pick says why on hover.
    fn topology(&mut self, ui: &mut Ui, f: &Field, entity: schema::Side3, body_key: &'static str, obj: &mut Map<String, Value>, path: &str) {
        let id = self.id(path);
        let body = self.body_of(body_key);
        let named = match &body {
            Body::Named(b) => Some(b.as_str()),
            Body::Any | Body::Unset(_) => None,
        };
        let found = topology_pick(self.cx.selection, entity, named);
        let mut text = obj.get(f.key).and_then(Value::as_str).unwrap_or_default().to_string();
        let style = self.style;
        let help = f.help_text(self.cx.units);
        let tip = format!("The one {} selected in the view", entity.label());
        let refused = found.as_ref().err().cloned().unwrap_or_default();
        let (typed, pick) = fields::row(ui, &style, f.label, f.required, &help, |ui| {
            let font = egui::TextStyle::Button.resolve(ui.style());
            let button = crate::elide::width(ui, "Pick", &font) + 2.0 * ui.spacing().button_padding.x + ui.spacing().item_spacing.x;
            let typed = fields::text(ui, id, &mut text, f.hint, (fill(ui) - button).max(FIELD_MIN));
            let pick = kit::button(ui, "Pick", kit::Button::Enabled(found.is_ok()))
                .backing_on_hover_text(&tip)
                .backing_on_disabled_hover_text(&refused)
                .clicked();
            (typed, pick)
        });
        if pick && let Ok((b, n)) = found {
            obj.insert(f.key.into(), json!(n));
            if let Body::Unset(key) = body {
                self.picked_body = Some((key, b));
            }
            self.touch(path);
        } else if typed {
            if text.is_empty() {
                obj.remove(f.key);
            } else {
                obj.insert(f.key.into(), json!(text));
            }
            self.touch(path);
        }
    }

    /// "Create material…": opens the command that makes an item of `c`, then returns here.
    fn create_button(&mut self, ui: &mut Ui, c: Collection, path: &str) {
        if !self.cx.allow_create {
            return;
        }
        let r = c.requirement();
        let text = match r.provider().ends_with(".create") {
            true => format!("Create {}…", c.label()),
            false => format!("{}…", crate::command_label(r.provider())),
        };
        // Where its command is on the ribbon, by its label: never the command's id.
        let tip = format!("{}: {}", crate::command_label(r.provider()), r.place());
        if kit::button(ui, text, kit::Button::Normal).backing_on_hover_text(tip).clicked() {
            self.out.create = Some((c, path.to_string()));
        }
    }

    /// A list of node or element labels: a choice of what it holds, then that. An optional
    /// field's first choice is what leaving it empty means (its hint: "All" elements); Selection
    /// follows the labels picked in the viewport; Labels are typed as numbers and ranges
    /// (`1-5, 8`), kept while they do not parse, and Use selection copies the picked ones in.
    fn labels(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, f: &Field, of: schema::LabelOf) -> Option<Value> {
        ui.vertical(|ui| self.labels_in(ui, id, value, f, of)).inner
    }

    fn labels_in(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, f: &Field, of: schema::LabelOf) -> Option<Value> {
        let current: Option<Vec<u64>> = match value {
            None | Some(Value::Null) => Some(Vec::new()),
            Some(v) => v.as_array().and_then(|a| a.iter().map(Value::as_u64).collect()),
        };
        let Some(current) = current else { return value.and_then(|v| self.unshown(ui, v)) };
        let picked = match of {
            schema::LabelOf::Node => self.cx.picked.nodes.clone(),
            schema::LabelOf::Element => self.cx.picked.elements.clone(),
        };
        let as_value = |l: &[u64]| if l.is_empty() { Value::Null } else { json!(l) };
        // The choices: what empty means (an optional field), the selection, typed labels.
        let empty = (!f.required).then(|| capitalised(if f.hint.is_empty() { "none" } else { f.hint }));
        let mut choices: Vec<&str> = empty.iter().map(String::as_str).collect();
        choices.extend([SELECTION, TYPED]);
        let remembered = ui.data(|d| d.get_temp::<usize>(id.with("mode"))).filter(|&m| m < choices.len());
        let typed_at = choices.len() - 1;
        let mode = remembered.unwrap_or(if current.is_empty() && empty.is_some() { 0 } else { typed_at });
        let mut out = None;
        let width = fill(ui);
        if let Some(m) = fields::combo(ui, id.with("choice"), choices.get(mode).copied().unwrap_or(TYPED), &choices, width).filter(|&m| m != mode) {
            ui.data_mut(|d| d.insert_temp(id.with("mode"), m));
            match choices.get(m).copied() {
                Some(SELECTION) => out = Some(as_value(&picked)),
                Some(TYPED) => {}
                _ => out = Some(Value::Null),
            }
            return out;
        }
        match choices.get(mode).copied() {
            Some(SELECTION) => {
                let n = picked.len();
                let note = format!("{n} {}{} picked in the view (Select: {}s)", of.label(), if n == 1 { "" } else { "s" }, of.label());
                fields::note(ui, &Style { label_width: 0.0, ..self.style }, &note, self.style.dim);
                (picked != current).then(|| as_value(&picked))
            }
            Some(TYPED) => self.typed_labels(ui, id, &current, &picked, of, if f.required { f.hint } else { "" }),
            _ => None,
        }
    }

    /// Labels typed as numbers and ranges, and Use selection; `hint` (or `1, 2, 10-20`) shows
    /// while empty.
    fn typed_labels(&mut self, ui: &mut Ui, id: Id, current: &[u64], picked: &[u64], of: schema::LabelOf, hint: &str) -> Option<Value> {
        let hint = if hint.is_empty() { LABELS_HINT } else { hint };
        let shown = fields::format_labels(current);
        let mut text = ui.data(|d| d.get_temp::<(String, String)>(id)).filter(|(_, over)| *over == shown).map_or_else(|| shown.clone(), |(t, _)| t);
        let mut out = None;
        ui.vertical(|ui| {
            let bad = fields::parse_labels(&text, schema::MAX_LABELS).is_none();
            if bad {
                self.out.invalid += 1;
            }
            if fields::checked_text(ui, id, &mut text, hint, bad, fill(ui)).changed()
                && let Some(l) = fields::parse_labels(&text, schema::MAX_LABELS)
            {
                out = Some(if l.is_empty() { Value::Null } else { json!(l) });
            }
            let label = format!("Use selection ({} {}{})", picked.len(), of.label(), if picked.len() == 1 { "" } else { "s" });
            let tip = format!("The {}s picked in the viewport (Select: {}s)", of.label(), of.label());
            if kit::button(ui, label, kit::Button::Enabled(!picked.is_empty()))
                .backing_on_hover_text(&tip)
                .backing_on_disabled_hover_text(&tip)
                .clicked()
            {
                text = fields::format_labels(picked);
                out = Some(json!(picked));
            }
        });
        let over = out.as_ref().map_or(shown, |v| {
            v.as_array().map_or_else(String::new, |a| fields::format_labels(&a.iter().filter_map(Value::as_u64).collect::<Vec<_>>()))
        });
        ui.data_mut(|d| d.insert_temp(id, (text, over)));
        out
    }

    /// Element faces or edges typed as `element:side` ranges ([`fields::parse_sides`]); for faces,
    /// Use selection takes the faces picked in the viewport.
    fn sides(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, side: schema::Side, hint: &str) -> Option<Value> {
        let key = side.key();
        let current: Option<Vec<(u64, u64)>> = match value {
            None | Some(Value::Null) => Some(Vec::new()),
            Some(v) => v.as_array().and_then(|a| a.iter().map(|x| Some((x.get("element")?.as_u64()?, x.get(key)?.as_u64()?))).collect()),
        };
        let Some(current) = current else { return value.and_then(|v| self.unshown(ui, v)) };
        let to_value =
            |l: &[(u64, u64)]| if l.is_empty() { Value::Null } else { Value::Array(l.iter().map(|(e, s)| json!({"element": e, key: s})).collect()) };
        let shown = fields::format_sides(&current);
        let mut text = ui.data(|d| d.get_temp::<(String, String)>(id)).filter(|(_, over)| *over == shown).map_or_else(|| shown.clone(), |(t, _)| t);
        let mut out = None;
        let mut over = shown.clone();
        ui.vertical(|ui| {
            let bad = fields::parse_sides(&text, schema::MAX_LABELS).is_none();
            if bad {
                self.out.invalid += 1;
            }
            if fields::checked_text(ui, id, &mut text, hint, bad, fill(ui)).changed()
                && let Some(l) = fields::parse_sides(&text, schema::MAX_LABELS)
            {
                over = fields::format_sides(&l);
                out = Some(to_value(&l));
            }
            if side == schema::Side::Face {
                let picked = self.cx.picked.faces.clone();
                let label = format!("Use selection ({} face{})", picked.len(), if picked.len() == 1 { "" } else { "s" });
                let tip = "The element faces picked in the viewport (Select: Element faces)";
                if kit::button(ui, label, kit::Button::Enabled(!picked.is_empty()))
                    .backing_on_hover_text(tip)
                    .backing_on_disabled_hover_text(tip)
                    .clicked()
                {
                    text = fields::format_sides(&picked);
                    over = text.clone();
                    out = Some(to_value(&picked));
                }
            }
        });
        ui.data_mut(|d| d.insert_temp(id, (text, over)));
        out
    }

    /// A list of points: a row of x, y, z each, removable, and Add point.
    fn points(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, f: &Field, columns: &[&str], max: usize) -> Option<Value> {
        let current: Vec<Value> = match value {
            None | Some(Value::Null) => Vec::new(),
            Some(Value::Array(a)) if a.iter().all(Value::is_array) && a.len() <= MAX_ROWS => a.clone(),
            Some(v) => return self.unshown(ui, v),
        };
        let mut next = current.clone();
        let (mut changed, mut remove) = (false, None);
        // One line per row: the columns' names and units head the table once, the cells share the
        // width left by the remove button.
        let units: Vec<Option<String>> = (0..columns.len()).map(|i| f.dim().and_then(|d| d.unit_at(self.cx.units, None, i))).collect();
        let gap = 3.0;
        let remove_w = ui.spacing().interact_size.y + gap;
        let room = fill(ui) - remove_w;
        let n = columns.len().max(1) as f32;
        let cell = ((room - gap * (n - 1.0)) / n - 1.0).max(34.0);
        ui.vertical(|ui| {
            if !current.is_empty() {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = gap;
                    ui.add_space(remove_w - gap);
                    for (i, c) in columns.iter().enumerate() {
                        ui.allocate_ui_with_layout(egui::vec2(cell, 0.0), egui::Layout::top_down(egui::Align::Min), |ui| {
                            ui.set_width(cell);
                            ui.spacing_mut().item_spacing.y = 0.0;
                            for line in [Some(caption(c)), units.get(i).cloned().flatten()].into_iter().flatten() {
                                ui.add(egui::Label::new(RichText::new(line).small().color(self.style.dim)).truncate());
                            }
                        });
                    }
                });
            }
            for (i, p) in current.iter().enumerate() {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = gap;
                    if kit::button(ui, "×", kit::Button::Small).backing_on_hover_text("Remove this row").clicked() {
                        remove = Some(i);
                    }
                    if let Some(v) = self.vector(ui, id.with(i), Some(p), f, columns, false, Some(cell))
                        && let Some(slot) = next.get_mut(i)
                    {
                        *slot = v;
                        changed = true;
                    }
                });
            }
            if kit::button(ui, if columns == schema::XYZ { "Add point" } else { "Add row" }, kit::Button::Enabled(current.len() < max.min(MAX_ROWS)))
                .clicked()
            {
                next.push(Value::Array(vec![json!(0.0); columns.len()]));
                changed = true;
            }
        });
        if let Some(i) = remove {
            next.remove(i);
            changed = true;
        }
        changed.then_some(if next.is_empty() { Value::Null } else { Value::Array(next) })
    }

    /// Any of `options`: the kit's checkbox grid, two columns where the labels fit; none ticked
    /// leaves the key out.
    fn multi(&mut self, ui: &mut Ui, value: Option<&Value>, options: &[(&str, &str)]) -> Option<Value> {
        /// Columns of the grid (fewer when a label would be cut).
        const COLUMNS: usize = 2;
        let chosen: Vec<Value> = value.and_then(Value::as_array).cloned().unwrap_or_default();
        let before: Vec<bool> = options.iter().map(|(o, _)| chosen.contains(&schema::multi_value(o))).collect();
        let mut on = before.clone();
        let mut items: Vec<(&str, &mut bool)> = options.iter().map(|(_, label)| *label).zip(on.iter_mut()).collect();
        ui.vertical(|ui| kit::checkbox_grid(ui, &mut items, COLUMNS));
        // In the options' order.
        (on != before).then(|| {
            let next: Vec<Value> = options.iter().zip(&on).filter(|(_, t)| **t).map(|((o, _), _)| schema::multi_value(o)).collect();
            if next.is_empty() { Value::Null } else { Value::Array(next) }
        })
    }

    /// A number, or Auto: the checkbox, then the number when it is off.
    fn number_or_auto(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, f: &Field) -> Option<Value> {
        let auto = match value {
            None | Some(Value::Null) => f.default.is_some_and(|d| d.contains("auto")),
            Some(Value::String(s)) => s == "auto",
            Some(_) => false,
        };
        let mut on = auto;
        let mut out = None;
        ui.horizontal(|ui| {
            if kit::checkbox(ui, "Auto", &mut on).changed() {
                out = Some(if on { json!("auto") } else { json!(1.0) });
            }
            if !auto {
                let unit = f.unit_label(self.cx.units);
                let width = fill(ui);
                if let Some(v) = self.number(ui, id, value, f.hint, false, width, unit.as_deref()) {
                    out = Some(v);
                }
            }
        });
        out
    }

    /// One number, or with Per axis ticked one per axis: ticking it copies the number to every
    /// axis, unticking keeps the first axis's value.
    fn per_axis(&mut self, ui: &mut Ui, id: Id, value: Option<&Value>, f: &Field, labels: &[&str]) -> Option<Value> {
        let split = matches!(value, Some(Value::Array(_)));
        let mut on = split;
        let mut out = None;
        ui.vertical(|ui| {
            if kit::checkbox(ui, "Per axis", &mut on).backing_on_hover_text("A different value along each axis").changed() {
                out = Some(match (on, value) {
                    (true, Some(v)) if v.is_number() => Value::Array(vec![v.clone(); labels.len()]),
                    (true, _) => Value::Null,
                    (false, Some(Value::Array(a))) => a.first().cloned().unwrap_or(Value::Null),
                    (false, _) => Value::Null,
                });
            }
            if split {
                if let Some(v) = self.vector(ui, id.with("axes"), value, f, labels, false, None) {
                    out = Some(v);
                }
            } else {
                ui.horizontal(|ui| {
                    let unit = f.unit_label(self.cx.units);
                    let width = fill(ui);
                    if let Some(v) = self.number(ui, id, value, f.hint, false, width, unit.as_deref()) {
                        out = Some(v);
                    }
                });
            }
        });
        out
    }

    /// A group, a keyed variant or a list of rows: a sub-heading (a checkbox when optional, a
    /// remove control when [`addable`]), then its fields, indented.
    fn section(&mut self, ui: &mut Ui, f: &Field, obj: &mut Map<String, Value>, path: &str, depth: usize) {
        let present = present(obj, f);
        let mut on = present;
        ui.add_space(2.0);
        let help = f.help_text(self.cx.units);
        let title =
            |ui: &mut Ui| ui.label(RichText::new(f.label).font(crate::theme::label_font(ui.ctx(), solidcraft_theme::Tokens::get().font_label)));
        let chosen = present && self.cx.chosen.contains(&f.key);
        let heading = if f.required || chosen {
            title(ui)
        } else if addable(f) {
            ui.horizontal(|ui| {
                let heading = title(ui);
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let (rect, _) = ui.allocate_exact_size(egui::Vec2::splat(kit::row_height()), egui::Sense::hover());
                    solidcraft_ui_registry::publish_handle(&format!("dialog:section:{path}:remove"), rect.center());
                    if ui.push_id(path, |ui| kit::icon_button_at(ui, rect, "close", "Remove")).inner.clicked() {
                        on = false;
                    }
                });
                heading
            })
            .inner
        } else {
            kit::checkbox(ui, f.label, &mut on)
        };
        if !help.is_empty() {
            heading.backing_on_hover_text(help);
        }
        if !f.hint.is_empty() && !present {
            fields::note(ui, &Style { label_width: INDENT, ..self.style }, f.hint, self.style.dim);
        }
        if on != present {
            if on {
                self.add(f, obj, path);
            } else {
                obj.remove(f.key);
                self.touch(path);
            }
        }
        // A required table with no rows yet is still drawn, for its "+ Add" ([`Self::rows`]).
        if !on && !(f.required && matches!(f.kind, Kind::Rows { .. })) {
            return;
        }
        ui.horizontal(|ui| {
            ui.add_space(INDENT);
            ui.vertical(|ui| match f.kind {
                Kind::Group(fields) => {
                    if let Some(Value::Object(child)) = obj.get_mut(f.key) {
                        self.fields(ui, fields, fields, child, path, depth + 1);
                    }
                }
                Kind::Variants { tag, variants } => {
                    let Some(Value::Object(child)) = obj.get_mut(f.key) else {
                        if let Some(v) = obj.get(f.key).cloned()
                            && self.unshown(ui, &v).is_some()
                        {
                            obj.remove(f.key);
                            self.touch(path);
                        }
                        return;
                    };
                    let current = child.get(tag).and_then(Value::as_str).map(str::to_string);
                    let row = Field { label: "Type", required: true, ..*f };
                    let tag_path = join(path, tag);
                    if let Some(t) = self.variant_choice(ui, &row, variants, current.as_deref(), &tag_path) {
                        *child = schema::switch_variant(f, &[], child, &t);
                        self.touch(&tag_path);
                    }
                    self.problem_note(ui, &tag_path);
                    if let Some(v) = child.get(tag).and_then(Value::as_str).and_then(|t| f.kind.variant(t)) {
                        self.fields(ui, v.fields, v.fields, child, path, depth + 1);
                    }
                }
                Kind::Rows { fields, max } => self.rows(ui, fields, max, obj, f.key, path, depth),
                _ => {}
            });
        });
    }

    #[allow(clippy::too_many_arguments)]
    fn rows(&mut self, ui: &mut Ui, fields: &'static [Field], max: usize, obj: &mut Map<String, Value>, key: &str, path: &str, depth: usize) {
        match obj.get(key) {
            None | Some(Value::Null) | Some(Value::Array(_)) => {}
            Some(v) => {
                let v = v.clone();
                if self.unshown(ui, &v).is_some() {
                    obj.remove(key);
                    self.touch(path);
                }
                return;
            }
        }
        let mut remove = None;
        if let Some(Value::Array(list)) = obj.get_mut(key) {
            for (i, row) in list.iter_mut().enumerate().take(max) {
                ui.horizontal(|ui| {
                    ui.label(RichText::new(format!("{}", i + 1)).small().color(self.style.dim));
                    if kit::button(ui, "×", kit::Button::Small).backing_on_hover_text("Remove").clicked() {
                        remove = Some(i);
                    }
                });
                if let Value::Object(child) = row {
                    self.fields(ui, fields, fields, child, &format!("{path}/{i}"), depth + 1);
                }
            }
            if let Some(i) = remove {
                list.remove(i);
                self.touch(path);
            }
        }
        let face_rows = is_face_rows(fields);
        let existing_len = obj.get(key).and_then(Value::as_array).map_or(0, Vec::len);
        let can_add = existing_len < max;
        if !can_add && !face_rows {
            return;
        }
        ui.horizontal(|ui| {
            if can_add && kit::button(ui, "+ Add", kit::Button::Small).clicked() {
                let row = schema::prefill(fields, &json!({}));
                if let Some(Value::Array(list)) = obj.get_mut(key) {
                    list.push(row);
                } else {
                    obj.insert(key.into(), Value::Array(vec![row]));
                }
                self.touch(path);
            }
            if face_rows {
                let existing = obj.get(key).and_then(Value::as_array).map(Vec::as_slice).unwrap_or(&[]);
                let existing_set: std::collections::HashSet<(&str, &str)> =
                    existing.iter().filter_map(|r| Some((r.get("body").and_then(Value::as_str)?, r.get("face").and_then(Value::as_str)?))).collect();
                let (mut selected, mut to_add) = (0usize, 0usize);
                if let Some(sel) = self.cx.selection {
                    for (body, face) in crate::selection::geometry_face_refs(sel) {
                        selected += 1;
                        if !existing_set.contains(&(body, face)) {
                            to_add += 1;
                        }
                    }
                }
                let (label, tip) = if existing_len == 0 {
                    (
                        format!("Use selection ({selected} face{})", if selected == 1 { "" } else { "s" }),
                        "The geometry faces picked in the viewport (Select: Faces)",
                    )
                } else {
                    (
                        format!("Add selection ({to_add} face{})", if to_add == 1 { "" } else { "s" }),
                        "Add the selected geometry faces not already in this list (Select: Faces)",
                    )
                };
                let total = existing_len.saturating_add(to_add);
                let too_many = total > max;
                let enabled = to_add > 0 && !too_many;
                let disabled_tip = if too_many {
                    format!("At most {max} faces can be assigned at once ({total} total)")
                } else if selected > 0 {
                    "Selected faces are already in this list".to_string()
                } else {
                    tip.to_string()
                };
                if kit::button(ui, label, kit::Button::Enabled(enabled))
                    .backing_on_hover_text(tip)
                    .backing_on_disabled_hover_text(disabled_tip)
                    .clicked()
                    && let Some(sel) = self.cx.selection
                {
                    let mut new_rows: Vec<Value> = crate::selection::geometry_face_refs(sel)
                        .filter(|pair| !existing_set.contains(pair))
                        .map(|(body, face)| json!({"body": body, "face": face}))
                        .collect();
                    if let Some(Value::Array(list)) = obj.get_mut(key) {
                        list.append(&mut new_rows);
                    } else {
                        obj.insert(key.into(), Value::Array(new_rows));
                    }
                    self.touch(path);
                }
            }
        });
    }
}

/// Whether `fields` is a two-field `(body, face)` row schema (`FACE_ROW`).
fn is_face_rows(fields: &[Field]) -> bool {
    matches!(
        fields,
        [
            Field { key: "body", kind: Kind::Ref(Collection::Body), .. },
            Field { key: "face", kind: Kind::Topology { entity: schema::Side3::Face, body_key: "body" }, .. },
        ]
    )
}

/// An optional group a form adds through its "+ Add <word>" link ([`Field::adds`]) rather than a
/// checkbox.
fn addable(f: &Field) -> bool {
    !f.required && !f.adds.is_empty() && !f.key.is_empty() && matches!(f.kind, Kind::Group(_) | Kind::Variants { .. } | Kind::Rows { .. })
}

/// Whether `obj` holds `f`'s value.
fn present(obj: &Map<String, Value>, f: &Field) -> bool {
    obj.get(f.key).is_some_and(|v| !v.is_null())
}

/// What Pick takes for a topology name: the body and name of the one `entity` selected, of
/// `body` when the form names one; otherwise why it takes nothing.
fn topology_pick(selection: Option<&crate::selection::Selection>, entity: schema::Side3, body: Option<&str>) -> Result<(String, String), String> {
    let kind = entity.label();
    let one = |body| selection.and_then(|s| crate::selection::topology_name(s, kind, body));
    match (one(body), body) {
        (Some(found), _) => Ok(found),
        (None, Some(body)) => match one(None) {
            Some((other, name)) => Err(format!("{name} is a {kind} of {other}; this takes a {kind} of {body}")),
            None => Err(format!("Select one {kind} of {body} in the view")),
        },
        (None, None) => Err(format!("Select one {kind} in the view")),
    }
}

/// A label list's choice of the labels picked in the viewport, and of labels typed.
const SELECTION: &str = "Selection";
const TYPED: &str = "Labels";
/// What a label list's text shows while empty.
const LABELS_HINT: &str = "1, 2, 10-20";

/// `s` with its first letter upper-cased: a hint ("all") as a choice ("All").
fn capitalised(s: &str) -> String {
    let mut c = s.chars();
    c.next().map_or_else(String::new, |f| f.to_uppercase().chain(c).collect())
}

/// A vector component's caption: axis names upper-cased ("x" → "X"), others as they are ("E1").
fn caption(component: &str) -> String {
    if component.len() <= 3 && component.chars().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit()) {
        component.to_uppercase()
    } else {
        component.to_string()
    }
}

/// Whether any of `fields` (nested too) is a number whose unit follows the unit system.
/// What is missing or wrong in `params`, in the form's order: (field path, message), each
/// phrased with the field's label as the form shows it ([`schema::Problem::for_form`]).
pub fn messages(fields: &'static [Field], params: &Map<String, Value>) -> Vec<(String, String)> {
    schema::object_problems(fields, params)
        .into_iter()
        .map(|p| {
            let m = p.for_form();
            (p.path, m)
        })
        .collect()
}

/// A collection's label in the plural: "materials", "point masses", "bodies".
fn plural(label: &str) -> String {
    if let Some(stem) = label.strip_suffix('y') {
        format!("{stem}ies")
    } else if label.ends_with('s') {
        format!("{label}es")
    } else {
        format!("{label}s")
    }
}

/// Fill each empty required reference that has one obvious candidate, `pick(collection)` (the
/// browser's selection, or a collection's only item): the form starts with it filled in.
/// Returns whether anything was filled.
pub fn preselect(fields: &[Field], obj: &mut Map<String, Value>, pick: &dyn Fn(Collection) -> Option<String>) -> bool {
    preselect_in(fields, obj, pick, 0)
}

fn preselect_in(fields: &[Field], obj: &mut Map<String, Value>, pick: &dyn Fn(Collection) -> Option<String>, depth: usize) -> bool {
    if depth > MAX_DEPTH {
        return false;
    }
    let mut changed = false;
    for f in fields {
        match f.kind {
            Kind::Variants { tag, .. } if f.key.is_empty() => {
                if let Some(v) = obj.get(tag).and_then(Value::as_str).and_then(|t| f.kind.variant(t)) {
                    changed |= preselect_in(v.fields, obj, pick, depth + 1);
                }
            }
            Kind::Group(inner) => {
                if let Some(Value::Object(child)) = obj.get_mut(f.key) {
                    changed |= preselect_in(inner, child, pick, depth + 1);
                }
            }
            Kind::Variants { tag, .. } => {
                if let Some(Value::Object(child)) = obj.get_mut(f.key)
                    && let Some(v) = child.get(tag).and_then(Value::as_str).and_then(|t| f.kind.variant(t))
                {
                    changed |= preselect_in(v.fields, child, pick, depth + 1);
                }
            }
            Kind::Ref(c) if f.required && obj.get(f.key).is_none_or(Value::is_null) => {
                if let Some(name) = pick(c) {
                    obj.insert(f.key.into(), json!(name));
                    changed = true;
                }
            }
            _ => {}
        }
    }
    changed
}

/// A form widget's id: the form's `salt` and the field's `path`.
fn widget_id(salt: Id, path: &str) -> Id {
    Id::unique(("fc_form", salt, path))
}

/// Whether `obj` gives `f` a value (a flag given on).
fn given(obj: &Map<String, Value>, f: &Field) -> bool {
    obj.get(f.key).is_some_and(|v| !v.is_null() && *v != Value::Bool(false))
}

/// The member of `members`, an exactly-one-of group whose widgets are keyed by `id`, chosen in
/// this form while none is given.
fn kept_member(ui: &Ui, id: Id, members: &[&Field]) -> Option<usize> {
    let kept: Option<String> = ui.data(|d| d.get_temp(id.with("one_of")));
    kept.and_then(|k| members.iter().position(|m| m.key == k))
}

/// Which of `members`, an exactly-one-of group whose widgets are keyed by `id`, the form shows:
/// the one `obj` gives, else the one chosen last while its field is still empty, else the first.
fn chosen_member(ui: &Ui, id: Id, members: &[&Field], obj: &Map<String, Value>) -> usize {
    members.iter().position(|m| given(obj, m)).or_else(|| kept_member(ui, id, members)).unwrap_or(0)
}

/// The top-level exactly-one-of groups of `fields` ([`Field::one_of`]), each its members in
/// schema order.
fn one_of_groups(fields: &'static [Field]) -> Vec<Vec<&'static Field>> {
    let mut rows: Vec<&str> = Vec::new();
    for row in fields.iter().map(|f| f.one_of).filter(|r| !r.is_empty()) {
        if !rows.contains(&row) {
            rows.push(row);
        }
    }
    rows.into_iter().map(|row| fields.iter().filter(|f| f.one_of == row).collect()).collect()
}

/// The key of the member of `key`'s exactly-one-of group among top-level `fields` ([`Field::one_of`])
/// that the form keyed by `salt` shows for `params`; `None` when `key` is in no group.
pub(crate) fn one_of_shown(ui: &Ui, salt: Id, fields: &'static [Field], key: &str, params: &Map<String, Value>) -> Option<&'static str> {
    let members = one_of_groups(fields).into_iter().find(|g| g.iter().any(|f| f.key == key))?;
    let first = members.first()?;
    members.get(chosen_member(ui, widget_id(salt, first.key), &members, params)).map(|f| f.key)
}

/// The plain line Run waits with while an option chosen in an exactly-one-of group of `fields`
/// (in the form keyed by `salt`) has no value yet: "Give the direction." A flag's option is its
/// value, and an automatic one's empty field ([`Field::automatic`]) a value the command works out;
/// a group nothing was chosen in waits for nothing (its first option's empty field says what it
/// means).
pub(crate) fn one_of_waits(ui: &Ui, salt: Id, fields: &'static [Field], params: &Map<String, Value>) -> Option<String> {
    one_of_groups(fields).into_iter().find_map(|members| {
        let first = members.first()?;
        if members.iter().any(|m| given(params, m)) {
            return None;
        }
        let chosen = members.get(kept_member(ui, widget_id(salt, first.key), &members)?)?;
        (!chosen.automatic && !matches!(chosen.kind, Kind::Bool)).then(|| format!("Give the {}.", chosen.label.to_lowercase()))
    })
}

/// A one-of choice as a row of `labels` under its `label` (the one at `index` lit), published as
/// `form:<path>:<i>`, when they all fit the width left: `Some` with the one clicked, if any;
/// `None` when they do not fit.
fn options_fit(ui: &mut Ui, label: &str, labels: &[&str], index: usize, path: &str) -> Option<Option<usize>> {
    let font = egui::TextStyle::Button.resolve(ui.style());
    let pad = 2.0 * ui.spacing().button_padding.x;
    let needed: f32 = labels.iter().map(|l| crate::elide::width(ui, l, &font) + pad).sum();
    if needed > ui.available_width() {
        return None;
    }
    let targets: Vec<String> = (0..labels.len()).map(|i| format!("form:{path}:{i}")).collect();
    let targets: Vec<&str> = targets.iter().map(String::as_str).collect();
    Some(crate::pick_form::options_row(ui, label, labels, &targets, index))
}

/// Whether field `f` takes the form's whole width under its label, its value column (the width
/// left of `label_width`) too narrow for it: a drop-down per item (an item's name and its choice),
/// a drop-down whose longest choice would be cut there, or a table whose cells would cut their numbers.
fn stacked(ui: &Ui, f: &Field, label_width: f32) -> bool {
    match f.kind {
        Kind::RefChoices(..) => true,
        Kind::Choice(options) if f.key != "field" => {
            let font = egui::TextStyle::Button.resolve(ui.style());
            // The drop-down's text sits between its padding and its chevron, a square of its height.
            let chrome = 2.0 * ui.spacing().button_padding.x + ui.spacing().interact_size.y;
            let widest = options.iter().map(|(_, l)| crate::elide::width(ui, l, &font)).fold(0.0, f32::max);
            widest + chrome > ui.available_width() - label_width
        }
        Kind::Points { columns, .. } => {
            let room = ui.available_width() - label_width - ui.spacing().interact_size.y;
            room / (columns.len().max(1) as f32) < VECTOR_MIN
        }
        _ => false,
    }
}

/// A choice drop-down's label and rows for `options` holding `current`. Unset, a choice with a
/// default runs with it, so it shows the default and offers no other row; an optional one without
/// a default offers to be left unset, labelled as unset shows (its hint).
fn choice_rows<'a>(f: &'a Field, options: &[(&'a str, &'a str)], current: Option<&'a str>) -> (&'a str, Vec<&'a str>) {
    let default = f.default.and_then(|d| serde_json::from_str::<Value>(d).ok());
    let default = options.iter().map(|(v, _)| *v).find(|v| default.as_ref().is_some_and(|d| d == v));
    let unset = if f.hint.is_empty() { "—" } else { f.hint };
    let shown = current.or(default);
    let selected = options.iter().find(|(v, _)| Some(*v) == shown).map_or(shown.unwrap_or(unset), |(_, l)| *l);
    let mut labels: Vec<&str> = options.iter().map(|(_, l)| *l).collect();
    if !f.required && default.is_none() {
        labels.push(unset);
    }
    (selected, labels)
}

#[cfg(test)]
pub(crate) mod tests {
    use egui::Color32;

    use super::*;

    /// Partitioned's drop-down per cell, and its Other cells choice in a narrow value column, take
    /// the form's width under their label, so no choice is cut to "(de…".
    #[test]
    fn wide_choices_take_the_forms_width() {
        let Some(cells) = fieldcraft_engine::find_command("mesh.cells").and_then(|c| c.form) else { panic!("the cells form") };
        let field = |k: &str| cells.iter().find(|f| f.key == k).unwrap_or_else(|| panic!("{k}"));
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            ui.allocate_ui(egui::vec2(380.0, 600.0), |ui| {
                ui.set_max_width(380.0);
                assert!(stacked(ui, field("methods"), 170.0));
                assert!(stacked(ui, field("default"), 280.0), "\"All hex (conforming blocks)\" is cut in a 100 pt column");
            });
        });
        out.textures_delta.clear();
    }

    /// Every command's form draws, with its defaults and with hostile parameters, with and without
    /// items to reference, without panicking, and drawing alone changes nothing.
    #[test]
    fn every_form_draws() {
        let ctx = egui::Context::default();
        let one = |c: Collection| vec![format!("{}1", c.label())];
        let none = |_: Collection| Vec::new();
        let hostile =
            [json!({}), json!({"type": 7, "name": [], "elastic": "x", "target": {"set": 1, "reference_point": 2}, "values": [1], "geometry": {}})];
        for (c, names) in fieldcraft_engine::commands().iter().flat_map(|c| [(c, &one as &dyn Fn(Collection) -> Vec<String>), (c, &none)]) {
            let Some(form) = c.form else { continue };
            for start in hostile.iter().chain([&schema::prefill(form, &json!({}))]) {
                let mut params = start.as_object().cloned().unwrap_or_default();
                let before = params.clone();
                let mut outcome = Outcome::default();
                let width = crate::context::inner_width();
                let mut used = 0.0;
                let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                    let touched = BTreeSet::new();
                    let cx = Context {
                        units: &mm(),
                        names,
                        salt: Id::unique(c.id),
                        touched: &touched,
                        attempted: true,
                        refused: None,
                        problems: &messages(form, &params),
                        picked: Picked::default(),
                        selection: None,
                        browse_path: None,
                        allow_create: true,
                        hidden: &[],
                        chosen: &[],
                    };
                    ui.vertical(|ui| {
                        ui.set_max_width(width);
                        outcome = show(ui, &Tokens::get(false), &cx, form, &mut params);
                        used = ui.min_rect().width();
                    });
                });
                // Wider would push the context panel over the viewport.
                assert!(used <= width + 0.5, "{}: {used}", c.id);
                out.textures_delta.clear();
                assert!(!outcome.changed, "{}", c.id);
                assert_eq!(params, before, "{}", c.id);
            }
        }
    }

    /// Which alternative each choice point of a form (a [`Kind::Variants`], a [`Kind::Either`], the
    /// two sides of a [`Kind::NameOr`] or [`Kind::NameOrValue`]) takes in the next example, by the
    /// point's path: each takes its alternatives in turn, then the first.
    #[derive(Default)]
    struct Cover {
        next: BTreeMap<String, usize>,
        /// Whether the example being built took an alternative no earlier one took.
        fresh: bool,
        /// The shapes the example being built holds: each kind of field, and which side of a
        /// choice point it took ([`kind_name`] and the `Kind:side` names).
        shapes: BTreeSet<&'static str>,
    }

    /// A kind's name, for the shapes an example holds. Every kind is named, so a new one is a
    /// shape the representative examples must draw.
    fn kind_name(kind: &Kind) -> &'static str {
        match kind {
            Kind::Number { .. } => "Number",
            Kind::Integer { .. } => "Integer",
            Kind::Text => "Text",
            Kind::Path { .. } => "Path",
            Kind::Bool => "Bool",
            Kind::Choice(_) => "Choice",
            Kind::Vector { .. } => "Vector",
            Kind::Ref(_) => "Ref",
            Kind::RefList(_) => "RefList",
            Kind::RefChoices(..) => "RefChoices",
            Kind::Group(_) => "Group",
            Kind::Variants { .. } => "Variants",
            Kind::Either(_) => "Either",
            Kind::Unit => "Unit",
            Kind::Rows { .. } => "Rows",
            Kind::Labels(_) => "Labels",
            Kind::Points { .. } => "Points",
            Kind::Multi(_) => "Multi",
            Kind::NumberOrAuto { .. } => "NumberOrAuto",
            Kind::PerAxis { .. } => "PerAxis",
            Kind::Tuple { .. } => "Tuple",
            Kind::NameOr { .. } => "NameOr",
            Kind::RefText(_) => "RefText",
            Kind::RefMap { .. } => "RefMap",
            Kind::Sides(_) => "Sides",
            Kind::List { .. } => "List",
            Kind::NameOrValue { .. } => "NameOrValue",
            Kind::Topology { .. } => "Topology",
            Kind::Seq(_) => "Seq",
        }
    }

    impl Cover {
        fn pick(&mut self, path: &str, alternatives: usize) -> usize {
            let next = self.next.entry(path.to_owned()).or_default();
            if *next >= alternatives {
                return 0;
            }
            self.fresh = true;
            *next += 1;
            *next - 1
        }
    }

    /// The name the form tests offer for an item of `c`.
    fn name_of(c: Collection) -> String {
        format!("{}1", c.label())
    }

    /// A valid value of every kind of field, as a script may give it, so every widget is drawn
    /// with something in it; `cover` chooses the alternatives.
    fn example(f: &Field, path: &str, depth: usize, cover: &mut Cover) -> Value {
        if depth > MAX_DEPTH {
            return Value::Null;
        }
        cover.shapes.insert(kind_name(&f.kind));
        match f.kind {
            Kind::Number { min, max, .. } => json!(match (min, max) {
                (Some(a), Some(b)) => (a + b) / 2.0,
                (Some(a), None) => a + 1.0,
                (None, Some(b)) => b - 1.0,
                (None, None) => 1.0,
            }),
            Kind::Integer { min, max } => json!(min.max(1).min(max)),
            Kind::Text | Kind::Path { .. } | Kind::Topology { .. } => json!("x"),
            Kind::Ref(c) => json!(name_of(c)),
            Kind::Bool => json!(true),
            Kind::Choice(options) => options.first().map_or(Value::Null, |(v, _)| json!(v)),
            Kind::Vector { labels, .. } => json!(vec![1.0; labels.len()]),
            Kind::Tuple { labels, .. } => json!(vec![1; labels.len()]),
            Kind::PerAxis { labels, .. } => match cover.pick(path, 2) {
                0 => json!(1.0),
                _ => {
                    cover.shapes.insert("PerAxis:axes");
                    json!(vec![1.0; labels.len()])
                }
            },
            Kind::NumberOrAuto { .. } => match cover.pick(path, 2) {
                0 => json!("auto"),
                _ => {
                    cover.shapes.insert("NumberOrAuto:number");
                    json!(1.0)
                }
            },
            Kind::RefList(c) => json!([name_of(c)]),
            Kind::RefChoices(c, options) => options.first().map_or(Value::Null, |(v, _)| json!({name_of(c): v})),
            Kind::RefText(c) => json!({name_of(c): "y"}),
            Kind::RefMap { collection, item, .. } => {
                json!({name_of(collection): example(item, &format!("{path}/{}", name_of(collection)), depth + 1, cover)})
            }
            Kind::Group(fields) => Value::Object(fields_example(fields, path, depth + 1, cover)),
            Kind::NameOr { name, fields, .. } => match cover.pick(path, 2) {
                0 => {
                    cover.shapes.insert("NameOr:object");
                    Value::Object(fields_example(fields, path, depth + 1, cover))
                }
                _ => {
                    cover.shapes.insert("NameOr:name");
                    example(name, &format!("{path}/name"), depth + 1, cover)
                }
            },
            Kind::Variants { tag, variants } => {
                let Some(v) = variants.get(cover.pick(path, variants.len())) else { return Value::Null };
                let mut o = fields_example(v.fields, &format!("{path}/{}", v.tag), depth + 1, cover);
                o.insert(tag.into(), json!(v.tag));
                Value::Object(o)
            }
            Kind::Either(options) => {
                let Some(o) = options.get(cover.pick(path, options.len())) else { return Value::Null };
                match o.kind {
                    Kind::Unit => {
                        cover.shapes.insert("Either:unit");
                        json!(o.key)
                    }
                    _ => {
                        cover.shapes.insert("Either:value");
                        json!({o.key: example(o, &format!("{path}/{}", o.key), depth + 1, cover)})
                    }
                }
            }
            Kind::Unit => json!(f.key),
            Kind::Rows { fields, .. } => json!([fields_example(fields, &format!("{path}/0"), depth + 1, cover)]),
            Kind::Labels(_) => json!([1, 2]),
            Kind::Sides(side) => json!([{"element": 1, side.key(): 1}]),
            Kind::Points { columns, .. } => json!([vec![1.0; columns.len()]]),
            Kind::Multi(options) => options.first().map_or(Value::Null, |(o, _)| json!([schema::multi_value(o)])),
            Kind::List { item, .. } => json!([example(item, &format!("{path}/0"), depth + 1, cover)]),
            Kind::NameOrValue { name, value } => match cover.pick(path, 2) {
                0 => {
                    cover.shapes.insert("NameOrValue:value");
                    example(value, &format!("{path}/value"), depth + 1, cover)
                }
                _ => {
                    cover.shapes.insert("NameOrValue:name");
                    example(name, &format!("{path}/name"), depth + 1, cover)
                }
            },
            Kind::Seq(items) => {
                json!(items.iter().enumerate().map(|(i, item)| example(item, &format!("{path}/{i}"), depth + 1, cover)).collect::<Vec<_>>())
            }
        }
    }

    /// A value for every field of `fields` under `path` (`depth` levels down).
    fn fields_example(fields: &[Field], path: &str, depth: usize, cover: &mut Cover) -> Map<String, Value> {
        let mut o = Map::new();
        for f in fields {
            match f.kind {
                // The variant's fields sit in the parent object, beside the tag.
                Kind::Variants { tag, variants } if f.key.is_empty() => {
                    cover.shapes.insert("Variants:inline");
                    let at = format!("{path}/{tag}");
                    if let Some(v) = variants.get(cover.pick(&at, variants.len())) {
                        o.insert(tag.into(), json!(v.tag));
                        o.extend(fields_example(v.fields, &format!("{at}/{}", v.tag), depth + 1, cover));
                    }
                }
                _ => {
                    o.insert(f.key.into(), example(f, &format!("{path}/{}", f.key), depth, cover));
                }
            }
        }
        o
    }

    /// Values for a form that, between them, take every alternative of every choice point (each
    /// variant, each option, both sides of a name-or), so every kind of field it can show is
    /// drawn holding a value. Each example takes at least one alternative no earlier one took,
    /// and a form has finitely many, so the walk ends.
    pub(crate) fn examples(fields: &[Field]) -> Vec<Map<String, Value>> {
        shaped_examples(fields).into_iter().map(|(example, _)| example).collect()
    }

    /// [`examples`], each with the shapes it holds.
    fn shaped_examples(fields: &[Field]) -> Vec<(Map<String, Value>, BTreeSet<&'static str>)> {
        let mut cover = Cover::default();
        let first = fields_example(fields, "", 0, &mut cover);
        let mut all = vec![(first, std::mem::take(&mut cover.shapes))];
        loop {
            cover.fresh = false;
            let next = fields_example(fields, "", 0, &mut cover);
            let shapes = std::mem::take(&mut cover.shapes);
            if !cover.fresh {
                return all;
            }
            all.push((next, shapes));
        }
    }

    /// Few examples, over all commands' forms, that between them hold every shape any example
    /// holds: each kind of field, both sides of every name-or, unit and valued Either options,
    /// and inline variants. The trunk's no-JSON tests draw these; the heavy ones draw every
    /// example of every form.
    pub(crate) fn representatives() -> Vec<(&'static fieldcraft_engine::CommandSpec, Map<String, Value>)> {
        let mut seen = BTreeSet::new();
        let mut out = Vec::new();
        for c in fieldcraft_engine::commands() {
            let Some(form) = c.form else { continue };
            for (example, shapes) in shaped_examples(form) {
                if !shapes.is_subset(&seen) {
                    seen.extend(shapes);
                    out.push((c, example));
                }
            }
        }
        out
    }

    /// The representatives hold every shape any example of any form holds.
    #[test]
    fn the_representatives_hold_every_shape() {
        let every: BTreeSet<&str> =
            fieldcraft_engine::commands().iter().filter_map(|c| c.form).flat_map(shaped_examples).flat_map(|(_, shapes)| shapes).collect();
        let mut held = BTreeSet::new();
        let forms: BTreeMap<&str, &[Field]> = fieldcraft_engine::commands().iter().filter_map(|c| c.form.map(|f| (c.id, f))).collect();
        for (c, example) in representatives() {
            let shapes = shaped_examples(forms.get(c.id).copied().unwrap_or_default());
            held.extend(shapes.into_iter().filter(|(e, _)| *e == example).flat_map(|(_, s)| s));
        }
        assert_eq!(held, every);
        for shape in [
            "Seq",
            "NameOr:name",
            "NameOr:object",
            "NameOrValue:name",
            "NameOrValue:value",
            "Either:unit",
            "Either:value",
            "Variants",
            "Variants:inline",
        ] {
            assert!(every.contains(shape), "some form holds {shape}");
        }
    }

    /// ux1 J2: every field of every command's form, holding a value, is drawn by a widget of its
    /// kind: never as JSON text, never "set in JSON".
    #[test]
    fn every_field_has_a_widget() {
        let ctx = egui::Context::default();
        let names = |c: Collection| vec![name_of(c)];
        let (mut missing, mut invalid) = (Vec::new(), Vec::new());
        for c in fieldcraft_engine::commands() {
            let Some(form) = c.form else { continue };
            for mut params in examples(form) {
                let problems = messages(form, &params);
                if !problems.is_empty() {
                    invalid.push(format!("{} {}: {problems:?}", c.id, Value::Object(params.clone())));
                }
                let mut outcome = Outcome::default();
                let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                    let touched = BTreeSet::new();
                    let cx = Context {
                        units: &mm(),
                        names: &names,
                        salt: Id::unique(c.id),
                        touched: &touched,
                        attempted: false,
                        refused: None,
                        problems: &[],
                        picked: Picked::default(),
                        selection: None,
                        browse_path: None,
                        allow_create: true,
                        hidden: &[],
                        chosen: &[],
                    };
                    ui.vertical(|ui| {
                        ui.set_max_width(crate::context::inner_width());
                        outcome = show(ui, &Tokens::get(false), &cx, form, &mut params);
                    });
                });
                let json_text = out.shapes.iter().any(|c| matches!(&c.shape, egui::Shape::Text(t) if t.galley.text().contains(['{', '[', '"'])));
                out.textures_delta.clear();
                if outcome.unshown > 0 || json_text {
                    missing.push(format!(
                        "{} {} ({} unshown{})",
                        c.id,
                        Value::Object(params),
                        outcome.unshown,
                        if json_text { ", JSON text" } else { "" }
                    ));
                }
            }
        }
        assert!(invalid.is_empty(), "examples the form refuses:\n{}", invalid.join("\n"));
        assert!(missing.is_empty(), "{missing:#?}");
    }

    /// `v` with each of its numbers that is not a whole one replaced by `with`.
    fn each_number(v: &mut Value, with: &mut dyn FnMut(&mut Value)) {
        match v {
            Value::Number(n) if n.is_f64() => with(v),
            Value::Array(a) => a.iter_mut().for_each(|x| each_number(x, with)),
            Value::Object(o) => o.values_mut().for_each(|x| each_number(x, with)),
            _ => {}
        }
    }

    /// The unit the engine reads each number of `params` in, by the number's text (every number is
    /// given once); `None` for one without a unit.
    fn units_read(form: &[Field], params: &Value, units: &DisplaySystem) -> BTreeMap<String, Option<String>> {
        use fieldcraft_engine::units::{convert_params, with_units};
        let mut out = BTreeMap::new();
        each_number(&mut params.clone(), &mut |n| {
            out.insert(n.to_string(), None);
        });
        fn given(v: &Value, out: &mut BTreeMap<String, Option<String>>) {
            match v {
                Value::Object(o) => match (o.get("value"), o.get("unit").and_then(Value::as_str)) {
                    (Some(n), Some(unit)) if o.len() == 2 => {
                        out.insert(n.to_string(), Some(unit.to_string()));
                    }
                    _ => o.values().for_each(|x| given(x, out)),
                },
                Value::Array(a) => a.iter().for_each(|x| given(x, out)),
                _ => {}
            }
        }
        // Those that follow the display system: the engine writes their unit beside them.
        let mut written = with_units(form, params, units);
        given(&written, &mut out);
        // Those in fixed degrees: given in radians, the engine turns them into degrees, while a
        // number without a unit is left as it is given.
        let mut asked = Vec::new();
        each_number(&mut written, &mut |n| {
            if out.get(&n.to_string()).is_some_and(Option::is_none) {
                asked.push(n.to_string());
                *n = json!(format!("{n} rad"));
            }
        });
        let read = convert_params(form, &written, units, units).unwrap_or_else(|e| panic!("{written}: {e}"));
        let left = read.to_string();
        for n in asked {
            if !left.contains(&format!("\"{n} rad\"")) {
                out.insert(n, Some("deg".into()));
            }
        }
        out
    }

    /// `params` as many times as its widest exactly-one-of row has alternatives, each time with
    /// one of them: the form shows only the one given.
    fn one_of_each(form: &'static [Field], params: &Map<String, Value>) -> Vec<Map<String, Value>> {
        let groups = one_of_groups(form);
        let widest = groups.iter().map(Vec::len).max().unwrap_or(1);
        (0..widest)
            .map(|i| {
                let mut one = params.clone();
                for members in &groups {
                    let kept = members.get(i).or(members.first()).map(|f| f.key);
                    one.retain(|k, _| Some(k.as_str()) == kept || !members.iter().any(|f| f.key == k));
                }
                one
            })
            .collect()
    }

    /// Every number of every command's form stands beside the unit the engine reads it in, and a
    /// number without a unit beside none: each component of a vector, each column of a list of
    /// points, a spring along a direction and about it, in two display systems. A new form cannot
    /// show one unit and mean another.
    #[test]
    fn every_number_shows_the_unit_the_engine_reads_it_in() {
        use fieldcraft_model::units::{Preset, Unit};
        let ctx = egui::Context::default();
        let names = |c: Collection| vec![name_of(c)];
        let touched = BTreeSet::new();
        let (mut wrong, mut checked) = (BTreeSet::new(), 0);
        for (preset, direction) in [(Preset::MmTonneS, 1), (Preset::MKgS, 5)] {
            let units = DisplaySystem::new(preset);
            for c in fieldcraft_engine::commands() {
                let Some(form) = c.form else { continue };
                for params in examples(form).iter().flat_map(|p| one_of_each(form, p)) {
                    let mut params = Value::Object(params);
                    let mut next = 1000.5;
                    each_number(&mut params, &mut |n| {
                        next += 1.0;
                        *n = json!(next);
                    });
                    turn(&mut params, direction);
                    let read = units_read(form, &params, &units);
                    let Value::Object(mut params) = params else { continue };
                    let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                        let cx = Context {
                            units: &units,
                            names: &names,
                            salt: Id::unique(c.id),
                            touched: &touched,
                            attempted: false,
                            refused: None,
                            problems: &[],
                            picked: Picked::default(),
                            selection: None,
                            browse_path: None,
                            allow_create: true,
                            hidden: &[],
                            chosen: &[],
                        };
                        ui.vertical(|ui| {
                            ui.set_max_width(crate::context::inner_width());
                            show(ui, &Tokens::get(false), &cx, form, &mut params);
                        });
                    });
                    out.textures_delta.clear();
                    let texts: Vec<(&str, egui::Rect)> = out
                        .shapes
                        .iter()
                        .filter_map(|s| if let egui::Shape::Text(t) = &s.shape { Some((t.galley.text(), t.visual_bounding_rect())) } else { None })
                        .collect();
                    for (number, unit) in &read {
                        checked += 1;
                        match shown_unit(&texts, number) {
                            None => _ = wrong.insert(format!("{}: {number} is not drawn, from {}", c.id, json!(params))),
                            // What stands beside a number without a unit may be the next caption.
                            Some(shown) if unit.is_none() && shown.is_none_or(|t| Unit::parse(t).is_err()) => {}
                            Some(shown) if shown == unit.as_deref() => {}
                            Some(shown) => _ = wrong.insert(format!("{}: {number} shows {shown:?}, read in {unit:?}, from {}", c.id, json!(params))),
                        }
                    }
                }
            }
        }
        assert!(checked > 1000, "{checked} numbers");
        assert!(wrong.is_empty(), "{} of {checked}:\n{}", wrong.len(), wrong.into_iter().collect::<Vec<_>>().join("\n"));
    }

    /// Every degree of freedom a value names, set to `direction`: 1 to 3 along an axis, 4 to 6
    /// about it.
    fn turn(v: &mut Value, direction: u64) {
        match v {
            Value::Object(o) => o
                .iter_mut()
                .for_each(|(k, x)| if matches!(k.as_str(), "direction" | "dof") && x.is_u64() { *x = json!(direction) } else { turn(x, direction) }),
            Value::Array(a) => a.iter_mut().for_each(|x| turn(x, direction)),
            _ => {}
        }
    }

    /// What stands where `number`'s unit goes in a drawn form (`texts` in drawing order): the text
    /// after it on its line, or the unit in its column's heading in a list of points. `None` when
    /// the number is not drawn.
    fn shown_unit<'a>(texts: &[(&'a str, egui::Rect)], number: &str) -> Option<Option<&'a str>> {
        let is_number = |t: &str| t.parse::<f64>().is_ok();
        let i = texts.iter().position(|(t, _)| *t == number)?;
        let (_, at) = texts.get(i)?;
        // A row of a list of points: its remove button, then its numbers. The headings stand over the first row,
        // each a caption with its unit under it: the last text that starts left of the number's middle.
        let row = texts[..i].iter().rposition(|(t, _)| !is_number(t)).filter(|r| texts[*r].0 == "×");
        if row.is_some() {
            let first = texts[..i].iter().rposition(|(t, _)| !is_number(t) && *t != "×").map_or(0, |k| k + 1);
            let top = texts.get(first).map_or(at.top(), |(_, r)| r.top());
            let over = texts[..first].iter().filter(|(_, r)| r.left() <= at.center().x && r.bottom() <= top + 4.0 && r.top() > top - 60.0);
            return Some(over.max_by(|a, b| a.1.left().total_cmp(&b.1.left())).map(|(t, _)| *t));
        }
        Some(texts.get(i + 1).filter(|(_, r)| (r.center().y - at.center().y).abs() < 4.0 && r.left() > at.left()).map(|(t, _)| *t))
    }

    /// A camera's distance must be above zero: the form refuses 0, as `view.save` and
    /// `view.image.save` do, and takes any length above it.
    #[test]
    fn a_camera_distance_of_zero_is_refused() {
        for id in ["view.save", "view.image.save"] {
            let form = fieldcraft_engine::find_command(id).and_then(|c| c.form).unwrap();
            let at = |distance: f64| {
                let p = json!({"name": "V", "path": "v.png", "camera": {"yaw": 0, "pitch": 0, "distance": distance}});
                messages(form, &p.as_object().cloned().unwrap_or_default()).into_iter().map(|(path, _)| path).collect::<Vec<_>>()
            };
            assert_eq!(at(0.0), ["camera/distance"], "{id}");
            assert!(at(1e-6).is_empty() && at(300.0).is_empty(), "{id}: {:?} {:?}", at(1e-6), at(300.0));
        }
    }

    /// ux1 J2: a script's value a widget cannot show (text where a number goes, an object for a
    /// point) is worded read-only with Reset, which clears it to the default; never JSON.
    #[test]
    fn a_value_no_widget_shows_is_worded_with_reset() {
        let (_, changed, texts) = edit(WALLS, json!({"walls": {"x": 1}}), None, None);
        assert!(!changed && texts.iter().any(|t| t == "Reset") && !texts.iter().any(|t| t.contains(['{', '"'])), "{texts:?}");
        let (after, changed, _) = edit(WALLS, json!({"walls": {"x": 1}}), None, Some("Reset"));
        assert!(changed && after.get("walls").is_none(), "{after}");
        const POINT: &[Field] = &[schema::xyz("at", "At", schema::Dim::Length)];
        let (_, _, texts) = edit(POINT, json!({"at": {"x": [1, 2]}}), None, None);
        assert!(texts.iter().any(|t| t == "Reset") && !texts.iter().any(|t| t.contains(['{', '[', '"'])), "{texts:?}");
        let (after, changed, _) = edit(POINT, json!({"at": "here"}), None, Some("Reset"));
        assert!(changed && after.get("at").is_none(), "{after}");
    }

    /// ux1 J2: an optional label list is a choice first: what leaving it empty means (mesh.quality's
    /// "All" elements), the selection, or typed labels; no text box asks for the word "all".
    #[test]
    fn a_label_list_is_a_choice_of_all_selection_or_labels() {
        let all = drawn("mesh.quality", &mm(), json!({}));
        let lines: Vec<&str> = all.lines().collect();
        assert!(lines.contains(&"All") && !lines.contains(&"all") && !lines.contains(&"1, 2, 10-20"), "{all}");
        let typed = drawn("mesh.quality", &mm(), json!({"elements": [1, 2, 3, 9]}));
        assert!(typed.lines().any(|l| l == "Labels") && typed.contains("1-3, 9"), "{typed}");
        // A required list has no empty choice: its labels, with the field's own hint.
        let element = drawn("mesh.element.add", &mm(), json!({}));
        assert!(element.lines().any(|l| l == "Labels") && element.contains("labels in order"), "{element}");
    }

    /// Every form's labels show whole, wrapped at most onto two lines, with their marks inside
    /// the label column (a drop-down stacked under its label: inside the form's width), at the
    /// context panel's width and at a narrow one, in a 1280×800 window.
    #[test]
    fn no_label_or_mark_is_clipped() {
        let ctx = egui::Context::default();
        let input =
            || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))), ..Default::default() };
        let one = |c: Collection| vec![format!("{} with a long name", c.label())];
        let mut checked = 0;
        for width in [crate::context::inner_width(), 200.0] {
            for c in fieldcraft_engine::commands() {
                let Some(form) = c.form else { continue };
                let mut params = schema::prefill(form, &json!({})).as_object().cloned().unwrap_or_default();
                let mut labels = BTreeSet::new();
                each_label(form, &mm(), 0, &mut |l, _, _| {
                    labels.insert(l.to_string());
                });
                let (mut left, mut column, mut cut, mut over) = (0.0, 0.0, Vec::new(), BTreeSet::new());
                let mut out = ctx.run_ui(input(), |ui| {
                    let touched = BTreeSet::new();
                    let cx = Context {
                        units: &mm(),
                        names: &one,
                        salt: Id::unique(c.id),
                        touched: &touched,
                        attempted: false,
                        refused: None,
                        problems: &[],
                        picked: Picked::default(),
                        selection: None,
                        browse_path: None,
                        allow_create: true,
                        hidden: &[],
                        chosen: &[],
                    };
                    ui.vertical(|ui| {
                        ui.set_max_width(width);
                        left = ui.min_rect().left();
                        column = label_column(ui, form, cx.units, width);
                        over.extend(form.iter().filter(|f| stacked(ui, f, column)).map(|f| f.label));
                        // Every label (also of sections not open), laid out as its row lays it out.
                        each_label(form, cx.units, 0, &mut |label, required, help| {
                            let wrap = column - fields::marks_width(required, help);
                            if fields::label_galley(ui, label, Color32::WHITE, wrap).elided {
                                cut.push(label.to_string());
                            }
                        });
                        show(ui, &Tokens::get(false), &cx, form, &mut params);
                    });
                });
                out.textures_delta.clear();
                assert!(cut.is_empty(), "{} at {width}: {cut:?} do not fit {column}", c.id);
                assert!(column <= width - FIELD_MIN, "{}: {column}", c.id);
                // A row's column starts at its label (nested rows are indented); its marks follow.
                let mut row_left = left;
                for shape in &out.shapes {
                    let egui::Shape::Text(t) = &shape.shape else { continue };
                    let text = t.galley.text();
                    let rect = t.galley.rect.translate(t.pos.to_vec2());
                    let end = row_left + column + 0.5;
                    if labels.contains(text) && rect.left() < left + width / 2.0 {
                        row_left = rect.left();
                        assert!(!t.galley.elided, "{} at {width}: `{text}` elided", c.id);
                        let end = if over.contains(text) { left + width } else { rect.left() + column };
                        assert!(rect.right() <= end + 0.5, "{} at {width}: `{text}` past the column", c.id);
                        checked += 1;
                    } else if (text == "*" || text == "i") && rect.left() < end {
                        assert!(rect.right() <= end, "{} at {width}: a mark past the column: {rect:?}", c.id);
                    }
                }
            }
        }
        assert!(checked > 100, "{checked}");
    }

    /// Long labels share the column: the Plasticity form's "Hardening modulus" shows whole.
    #[test]
    fn hardening_modulus_shows_whole() {
        let text = drawn("model.material.plasticity", &mm(), json!({"plastic": {"type": "bilinear"}}));
        assert!(text.lines().any(|l| l == "Hardening modulus"), "{text}");
    }

    /// In every form, each required field left empty is a problem, so OK waits, and the message
    /// names the field by its label, never by a JSON key.
    #[test]
    fn every_required_field_left_empty_is_named_by_its_label() {
        let mut checked = 0;
        for c in fieldcraft_engine::commands() {
            let Some(form) = c.form else { continue };
            let full = schema::prefill(form, &json!({}));
            let Some(full) = full.as_object() else { continue };
            for (path, message) in messages(form, full) {
                assert!(!message.contains('`'), "{}: {path}: {message}", c.id);
            }
            for f in form.iter().filter(|f| f.required) {
                let key = match f.kind {
                    Kind::Variants { tag, .. } if f.key.is_empty() => tag,
                    _ => f.key,
                };
                let mut params = full.clone();
                params.remove(key);
                let found: BTreeMap<String, String> = messages(form, &params).into_iter().collect();
                let message = found.get(key).unwrap_or_else(|| panic!("{}: `{key}` empty is no problem: {found:?}", c.id));
                assert!(message.starts_with(&format!("{}: ", f.label)), "{}: {message}", c.id);
                for m in found.values() {
                    assert!(!m.contains('`'), "{}: {m}", c.id);
                }
                checked += 1;
            }
        }
        assert!(checked > 50, "{checked}");
    }

    #[test]
    fn messages_read_as_the_form_shows_them() {
        let plasticity = fieldcraft_engine::find_command("model.material.plasticity").and_then(|c| c.form).unwrap();
        let m = messages(plasticity, &Map::new());
        assert_eq!(m.first(), Some(&("name".to_string(), "Material: choose a material".to_string())), "{m:?}");
        let load = fieldcraft_engine::find_command("model.load.create").and_then(|c| c.form).unwrap();
        let m: Vec<String> = messages(load, &json!({"type": "force"}).as_object().cloned().unwrap_or_default()).into_iter().map(|(_, m)| m).collect();
        assert_eq!(m, ["Name: enter a name", "Target: choose a set or a reference point", "Force: required"]);
    }

    /// A problem waits until its field is edited or OK is tried; a refused parameter shows at once.
    #[test]
    fn problems_show_once_touched_or_attempted() {
        let form = fieldcraft_engine::find_command("model.material.plasticity").and_then(|c| c.form).unwrap();
        let ctx = egui::Context::default();
        let draw = |touched: &BTreeSet<String>, attempted: bool, refused: Option<(&str, &str)>| {
            let mut shown = String::new();
            let mut params = Map::new();
            let names = |_: Collection| Vec::new();
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                let cx = Context {
                    units: &mm(),
                    names: &names,
                    salt: Id::unique("t"),
                    touched,
                    attempted,
                    refused,
                    problems: &messages(form, &params),
                    picked: Picked::default(),
                    selection: None,
                    browse_path: None,
                    allow_create: true,
                    hidden: &[],
                    chosen: &[],
                };
                show(ui, &Tokens::get(false), &cx, form, &mut params);
            });
            out.textures_delta.clear();
            // The text drawn this frame.
            for clipped in &out.shapes {
                if let egui::Shape::Text(t) = &clipped.shape {
                    shown.push_str(t.galley.text());
                    shown.push('\n');
                }
            }
            shown
        };
        let none = BTreeSet::new();
        assert!(!draw(&none, false, None).contains("choose a material"));
        assert!(draw(&none, true, None).contains("Material: choose a material"));
        let touched: BTreeSet<String> = ["name".to_string()].into();
        assert!(draw(&touched, false, None).contains("Material: choose a material"));
        let refused = draw(&none, false, Some(("name", "Material: names no material")));
        assert!(refused.contains("Material: names no material") && !refused.contains("choose a material"), "{refused}");
    }

    /// A [`Kind::Seq`] waits for every entry: the entries given so far stay with the form's
    /// widgets (shown), and the field stays out of the parameters until the list is whole.
    #[test]
    fn a_seq_waits_for_every_entry() {
        const ENTRIES: &[Field] = &[schema::int("", "Block", 0, 9), schema::int("", "Face", 1, 6)];
        const FORM: &[Field] = &[schema::seq("from", "From", ENTRIES)];
        let ctx = egui::Context::default();
        let salt = Id::unique("t");
        // The block chosen, the face not yet: as the widgets leave it after a first entry.
        ctx.data_mut(|d| d.insert_temp(salt.with(("seq", "from")), vec![json!(7), Value::Null]));
        let mut params = Map::new();
        let names = |_: Collection| Vec::new();
        let touched = BTreeSet::new();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let cx = Context {
                units: &mm(),
                names: &names,
                salt,
                touched: &touched,
                attempted: false,
                refused: None,
                problems: &[],
                picked: Picked::default(),
                selection: None,
                browse_path: None,
                allow_create: true,
                hidden: &[],
                chosen: &[],
            };
            show(ui, &Tokens::get(false), &cx, FORM, &mut params);
        });
        out.textures_delta.clear();
        let texts: Vec<String> =
            out.shapes.iter().filter_map(|c| if let egui::Shape::Text(t) = &c.shape { Some(t.galley.text().to_string()) } else { None }).collect();
        assert!(texts.iter().any(|t| t == "7"), "the block given is shown: {texts:?}");
        assert!(!params.contains_key("from"), "no half list in the parameters: {params:?}");
    }

    #[test]
    fn external_view_form_omits_untouched_names_and_submits_intentional_clears() {
        let form = fieldcraft_engine::find_command("results.external.view").unwrap().form.unwrap();
        let ctx = egui::Context::default();
        let units = DisplaySystem::default();
        let cx = Context {
            units: &units,
            names: &|_| Vec::new(),
            salt: Id::unique("external-clear"),
            touched: &BTreeSet::new(),
            attempted: false,
            refused: None,
            problems: &[],
            picked: Picked::default(),
            selection: None,
            browse_path: None,
            allow_create: true,
            hidden: &[],
            chosen: &[],
        };
        let draw = |params: &mut Map<String, Value>, events| {
            let mut out = ctx.run_ui(egui::RawInput { events, ..Default::default() }, |ui| {
                ui.set_width(400.);
                show(ui, &Tokens::get(false), &cx, form, params);
            });
            out.textures_delta.clear();
            out.shapes
                .iter()
                .filter(|p| matches!(&p.shape, egui::Shape::Text(t) if t.galley.text() == "Clear"))
                .map(|p| p.shape.visual_bounding_rect().center())
                .collect::<Vec<_>>()
        };
        let mut params = Map::new();
        let buttons = draw(&mut params, vec![]);
        assert!(params.is_empty());
        assert_eq!(buttons.len(), 2);
        for (key, pos) in ["field", "displacement"].into_iter().zip(buttons) {
            draw(&mut params, vec![egui::Event::PointerMoved(pos)]);
            for pressed in [true, false] {
                draw(
                    &mut params,
                    vec![egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed, modifiers: egui::Modifiers::default() }],
                );
            }
            assert_eq!(params.get(key), Some(&json!("")));
        }
    }

    /// The text a form draws, with `units`.
    fn drawn(id: &str, units: &DisplaySystem, params: Value) -> String {
        let form = fieldcraft_engine::find_command(id).and_then(|c| c.form).unwrap();
        let ctx = egui::Context::default();
        let mut params = params.as_object().cloned().unwrap_or_default();
        let names = |_: Collection| Vec::new();
        let touched = BTreeSet::new();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let cx = Context {
                units,
                names: &names,
                salt: Id::unique("t"),
                touched: &touched,
                attempted: false,
                refused: None,
                problems: &[],
                picked: Picked { nodes: vec![4, 5], ..Picked::default() },
                selection: None,
                browse_path: None,
                allow_create: true,
                hidden: &[],
                chosen: &[],
            };
            show(ui, &Tokens::get(false), &cx, form, &mut params);
        });
        out.textures_delta.clear();
        out.shapes
            .iter()
            .filter_map(|c| if let egui::Shape::Text(t) = &c.shape { Some(t.galley.text().to_string()) } else { None })
            .collect::<Vec<_>>()
            .join("\n")
    }

    /// One label column for every form at a panel width (A3-6): the form's share of the width,
    /// wider only for a form whose label would not fit it on two lines.
    #[test]
    fn forms_share_one_label_column() {
        let ctx = egui::Context::default();
        let width = crate::context::inner_width();
        let (mut shared, mut wider) = (0, Vec::new());
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let share = width * LABEL_SHARE;
            for c in fieldcraft_engine::commands() {
                let Some(form) = c.form else { continue };
                let column = label_column(ui, form, &mm(), width);
                assert!(column >= share - 0.5, "{}: {column} is narrower than {share}", c.id);
                if (column - share).abs() < 0.5 { shared += 1 } else { wider.push(c.id) }
            }
        });
        out.textures_delta.clear();
        assert!(shared > 100 && wider.len() < shared / 4, "{shared} share the column; wider: {wider:?}");
    }

    /// A field with a unit ends where one without does (A3-6): the unit sits in a gutter every
    /// row keeps, so the form's right edge is straight.
    #[test]
    fn fields_end_at_one_edge_with_or_without_a_unit() {
        let form = fieldcraft_engine::find_command("model.material.create").and_then(|c| c.form).unwrap();
        let ctx = egui::Context::default();
        let mut params = json!({"name": "Steel", "elastic": {"type": "isotropic"}}).as_object().cloned().unwrap_or_default();
        let names = |_: Collection| Vec::new();
        let touched = BTreeSet::new();
        let salt = Id::unique("t");
        for _ in 0..2 {
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                let cx = Context {
                    units: &mm(),
                    names: &names,
                    salt,
                    touched: &touched,
                    attempted: false,
                    refused: None,
                    problems: &[],
                    picked: Picked::default(),
                    selection: None,
                    browse_path: None,
                    allow_create: true,
                    hidden: &[],
                    chosen: &[],
                };
                ui.vertical(|ui| {
                    ui.set_max_width(crate::context::inner_width());
                    show(ui, &Tokens::get(false), &cx, form, &mut params);
                });
            });
            out.textures_delta.clear();
        }
        let right = |path: &str| ctx.read_response(Id::unique(("fc_form", salt, path))).map(|r| r.rect.right());
        let name = right("name").expect("the name field");
        for path in ["elastic/young", "elastic/poisson", "density"] {
            let r = right(path).unwrap_or_else(|| panic!("{path} is drawn"));
            assert!((r - name).abs() < 0.5, "{path} ends at {r}, the name at {name}");
        }
    }

    /// `id`'s form drawn once at the context panel's width from `params`, with the kit's
    /// registry holding what it drew.
    fn drawn_in_panel(ctx: &egui::Context, id: &str, params: Value) -> Vec<egui::Shape> {
        let form = fieldcraft_engine::find_command(id).and_then(|c| c.form).unwrap();
        let mut params = params.as_object().cloned().unwrap_or_default();
        let names = |_: Collection| Vec::new();
        let touched = BTreeSet::new();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            solidcraft_ui_registry::clear_handles();
            let cx = Context {
                units: &mm(),
                names: &names,
                salt: Id::unique("t"),
                touched: &touched,
                attempted: false,
                refused: None,
                problems: &[],
                picked: Picked::default(),
                selection: None,
                browse_path: None,
                allow_create: true,
                hidden: &[],
                chosen: &[],
            };
            ui.vertical(|ui| {
                ui.set_max_width(crate::context::inner_width());
                show(ui, &Tokens::get(false), &cx, form, &mut params);
            });
        });
        out.textures_delta.clear();
        out.shapes.into_iter().map(|c| c.shape).collect()
    }

    /// A multi-choice's options are the kit's checkbox grid: aligned columns and rows, never a
    /// line of whatever fits (A3-7).
    #[test]
    fn multi_choices_are_a_checkbox_grid() {
        drawn_in_panel(&egui::Context::default(), "model.step.create", json!({"name": "Load", "procedure": {"type": "static"}}));
        let boxes = solidcraft_ui_registry::rects("dialog:checkbox:");
        let labels = ["Displacement", "Reaction force", "Stress", "Strain", "Temperature", "Heat flux"];
        let rects: Vec<egui::Rect> =
            labels.iter().filter_map(|l| boxes.iter().find(|(n, _)| n == &format!("dialog:checkbox:{l}")).map(|(_, r)| *r)).collect();
        assert_eq!(rects.len(), labels.len(), "{boxes:?}");
        let distinct = |v: Vec<f32>| {
            v.iter().fold(Vec::<f32>::new(), |mut d, x| {
                if !d.iter().any(|y| (y - x).abs() < 0.5) {
                    d.push(*x);
                }
                d
            })
        };
        let columns = distinct(rects.iter().map(|r| r.left()).collect()).len();
        let rows = distinct(rects.iter().map(|r| r.top()).collect()).len();
        assert!(columns <= 2 && rows == labels.len().div_ceil(columns), "{columns} columns, {rows} rows: {rects:?}");
    }

    /// A vector's axis letters are at label size, centred on their fields, and the empty fields
    /// do not repeat them as placeholders (A3-9).
    #[test]
    fn vector_captions_sit_beside_their_fields() {
        let ctx = egui::Context::default();
        let shapes = drawn_in_panel(&ctx, "mesh.node.add", json!({}));
        let texts: Vec<&egui::epaint::TextShape> = shapes.iter().filter_map(|s| if let egui::Shape::Text(t) = s { Some(t) } else { None }).collect();
        assert!(!texts.iter().any(|t| ["x", "y", "z"].contains(&t.galley.text())), "a placeholder repeats the axis");
        let label = texts.iter().find(|t| t.galley.text() == "Position").expect("the row's label");
        let size = |t: &egui::epaint::TextShape| t.galley.job.sections.first().map_or(0.0, |x| x.format.font_id.size);
        for (i, axis) in ["X", "Y", "Z"].iter().enumerate() {
            let t = texts.iter().find(|t| t.galley.text() == *axis).unwrap_or_else(|| panic!("{axis}"));
            assert!((size(t) - size(label)).abs() < 0.01, "{axis} at {} against {}", size(t), size(label));
            let r = t.galley.rect.translate(t.pos.to_vec2());
            let field = ctx.read_response(Id::unique(("fc_form", Id::unique("t"), "xyz")).with(i)).expect("the component's field").rect;
            assert!((r.center().y - field.center().y).abs() < 1.0, "{axis} at {r:?}, its field at {field:?}");
            assert!(r.right() <= field.left(), "{axis} at {r:?} is before its field at {field:?}");
        }
    }

    /// A placeholder too long for its field is not cut: the field shows none and says it on
    /// hover (A3-10).
    #[test]
    fn placeholders_are_never_cut() {
        for (id, params) in [("mesh.tet.generate", json!({})), ("mesh.hex.generate", json!({})), ("model.set.create", json!({"name": "s"}))] {
            let shapes = drawn_in_panel(&egui::Context::default(), id, params);
            let cut: Vec<String> = shapes
                .iter()
                .filter_map(|s| if let egui::Shape::Text(t) = s { t.galley.elided.then(|| t.galley.text().to_string()) } else { None })
                .collect();
            assert!(cut.is_empty(), "{id}: {cut:?}");
        }
    }

    const WALL: Field = schema::text("wall", "Wall");
    const WALLS: &[Field] = &[schema::list("walls", "Walls", &WALL, 4)];
    const ALL: Field = schema::choice("frames", "All frames", &[("all", "All")]);
    const RANGE: Field = schema::tuple_from("range", "Range", &["From", "To"], 2, true, 0.0);
    const FRAMES: &[Field] = &[schema::name_or_value("frames", "Frames", &ALL, &RANGE)];
    const FACE: &[Field] = &[schema::text("body", "Body"), schema::topology("face", "Face", schema::Side3::Face, "body")];

    /// `fields` drawn from `params` frame after frame at the context panel's width; `click` is
    /// the text of a button to press (pressed on the second frame, released on the third).
    /// Returns the parameters after, whether they changed and the texts of the last frame.
    fn edit(
        fields: &'static [Field],
        params: Value,
        selection: Option<&crate::selection::Selection>,
        click: Option<&str>,
    ) -> (Value, bool, Vec<String>) {
        let ctx = egui::Context::default();
        let mut params = params.as_object().cloned().unwrap_or_default();
        let names = |_: Collection| Vec::new();
        let touched = BTreeSet::new();
        let (mut changed, mut texts, mut at) = (false, Vec::new(), None);
        for frame in 0..4 {
            let events = match (frame, at) {
                (1, Some(p)) => vec![
                    egui::Event::PointerMoved(p),
                    egui::Event::PointerButton { pos: p, button: egui::PointerButton::Primary, pressed: true, modifiers: Default::default() },
                ],
                (2, Some(p)) => {
                    vec![egui::Event::PointerButton { pos: p, button: egui::PointerButton::Primary, pressed: false, modifiers: Default::default() }]
                }
                _ => Vec::new(),
            };
            let raw = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))),
                events,
                ..Default::default()
            };
            let mut out = ctx.run_ui(raw, |ui| {
                let cx = Context {
                    units: &mm(),
                    names: &names,
                    salt: Id::unique("t"),
                    touched: &touched,
                    attempted: false,
                    refused: None,
                    problems: &[],
                    picked: Picked::default(),
                    selection,
                    browse_path: None,
                    allow_create: true,
                    hidden: &[],
                    chosen: &[],
                };
                ui.vertical(|ui| {
                    ui.set_max_width(crate::context::inner_width());
                    changed |= show(ui, &Tokens::get(false), &cx, fields, &mut params).changed;
                });
            });
            out.textures_delta.clear();
            texts = out
                .shapes
                .iter()
                .filter_map(|c| {
                    if let egui::Shape::Text(t) = &c.shape {
                        Some((t.galley.text().to_string(), t.galley.rect.translate(t.pos.to_vec2())))
                    } else {
                        None
                    }
                })
                .map(|(t, r)| {
                    if frame == 0 && click == Some(t.as_str()) && at.is_none() {
                        at = Some(r.center());
                    }
                    t
                })
                .collect();
        }
        if let Some(c) = click {
            assert!(at.is_some(), "no `{c}` to click in {texts:?}");
        }
        (Value::Object(params), changed, texts)
    }

    /// A list is a row per element with the item's own widget and a remove button, then Add;
    /// never its JSON (asks/P1-2).
    #[test]
    fn a_list_is_rows_of_its_items() {
        let (_, changed, texts) = edit(WALLS, json!({"walls": ["x_min", "F2:top"]}), None, None);
        assert!(!changed);
        assert!(texts.iter().any(|t| t == "x_min") && texts.iter().any(|t| t == "F2:top"), "{texts:?}");
        assert!(texts.iter().any(|t| t == "+ Add") && !texts.iter().any(|t| t.contains('[')), "{texts:?}");
        let (after, changed, _) = edit(WALLS, json!({"walls": ["x_min", "F2:top"]}), None, Some("×"));
        assert!(changed && after["walls"] == json!(["F2:top"]), "{after}");
        let (after, _, _) = edit(WALLS, json!({}), None, Some("+ Add"));
        assert_eq!(after["walls"].as_array().map(Vec::len), Some(1), "{after}");
    }

    /// A required table with no rows yet still shows "+ Add", which starts it with one row: the
    /// tabular amplitude's points (#1585).
    #[test]
    fn a_table_with_no_rows_yet_shows_add() {
        let form = fieldcraft_engine::find_command("model.amplitude.create").and_then(|c| c.form).unwrap();
        let (_, changed, texts) = edit(form, json!({"name": "ramp", "type": "tabular"}), None, None);
        assert!(!changed);
        assert!(texts.iter().any(|t| t == "+ Add"), "{texts:?}");
        let (after, changed, _) = edit(form, json!({"name": "ramp", "type": "tabular"}), None, Some("+ Add"));
        assert!(changed, "{after}");
        assert_eq!(after["points"].as_array().map(Vec::len), Some(1), "{after}");
    }

    /// A name-or-value is a choice between the two, then the chosen one's widget (asks/P1-2).
    #[test]
    fn a_name_or_value_shows_the_chosen_side() {
        let (_, _, texts) = edit(FRAMES, json!({"frames": "all"}), None, None);
        assert!(texts.iter().any(|t| t == "All") && !texts.iter().any(|t| t.contains('"')), "{texts:?}");
        let (_, _, texts) = edit(FRAMES, json!({"frames": [0, 5]}), None, None);
        assert!(["From", "To", "0", "5", "Range"].iter().all(|w| texts.iter().any(|t| t == w)), "{texts:?}");
        assert!(!texts.iter().any(|t| t.contains('[')), "{texts:?}");
    }

    /// A topology name has Pick, which takes the one selected entity of its kind (and its body
    /// when the form names none); with none selected it fills nothing (asks/P1-2).
    #[test]
    fn a_topology_name_is_picked_from_the_selection() {
        use crate::selection::{Item, Mode, Selection};
        let mut sel = Selection::default();
        sel.apply([Item::Geometry(fieldcraft_model::GeometryRef::face("Plate", "F3").unwrap())], Mode::Replace);
        let (after, changed, _) = edit(FACE, json!({}), Some(&sel), Some("Pick"));
        assert!(changed && after["face"] == "F3" && after["body"] == "Plate", "{after}");
        let (after, changed, _) = edit(FACE, json!({"body": "Post"}), Some(&sel), Some("Pick"));
        assert!(!changed && after.get("face").is_none(), "a face of another body: {after}");
        let (after, changed, _) = edit(FACE, json!({}), None, Some("Pick"));
        assert!(!changed && after.get("face").is_none(), "{after}");
    }

    /// A topology name drawn inside another field (mesh.hex.project's Fixed faces, a face
    /// target's Body faces) takes its body from the form: Pick refuses a face of another body and
    /// writes nothing, takes a face of the form's body, and with no body named also fills the
    /// form's Body (review no-JSON 1).
    #[test]
    fn a_nested_topology_name_is_picked_from_the_forms_body() {
        use crate::selection::{Item, Mode, Selection};
        let form = fieldcraft_engine::find_command("mesh.hex.project").and_then(|c| c.form).expect("mesh.hex.project has a form");
        let selected = |body: &str| {
            let mut sel = Selection::default();
            sel.apply([Item::Geometry(fieldcraft_model::GeometryRef::face(body, "F3").unwrap())], Mode::Replace);
            sel
        };
        let (plate, ball) = (selected("Plate"), selected("Ball"));
        for start in [json!({"body": "Ball", "fixed": ["F1"]}), json!({"body": "Ball", "faces": [{"to": ["F1"]}]})] {
            let (after, changed, _) = edit(form, start.clone(), Some(&plate), Some("Pick"));
            assert!(!changed && after == start, "a face of Plate in a form on Ball: {after}");
        }
        let (after, changed, _) = edit(form, json!({"body": "Ball", "fixed": ["F1"]}), Some(&ball), Some("Pick"));
        assert!(changed && after["fixed"] == json!(["F3"]) && after["body"] == "Ball", "{after}");
        let (after, changed, _) = edit(form, json!({"body": "Ball", "faces": [{"to": ["F1"]}]}), Some(&ball), Some("Pick"));
        assert!(changed && after["faces"][0]["to"] == json!(["F3"]) && after["body"] == "Ball", "{after}");
        let (after, changed, _) = edit(form, json!({"fixed": ["F1"]}), Some(&plate), Some("Pick"));
        assert!(changed && after["fixed"] == json!(["F3"]) && after["body"] == "Plate", "the form's Body takes the face's: {after}");
    }

    /// A Pick that takes nothing says why: the selected face is of another body, or no one face
    /// is selected.
    #[test]
    fn a_refused_pick_says_why() {
        use crate::selection::{Item, Mode, Selection};
        let mut sel = Selection::default();
        sel.apply([Item::Geometry(fieldcraft_model::GeometryRef::face("Plate", "F3").unwrap())], Mode::Replace);
        let face = schema::Side3::Face;
        assert_eq!(topology_pick(Some(&sel), face, Some("Ball")), Err("F3 is a face of Plate; this takes a face of Ball".to_string()));
        assert_eq!(topology_pick(None, face, Some("Ball")), Err("Select one face of Ball in the view".to_string()));
        assert_eq!(topology_pick(None, face, None), Err("Select one face in the view".to_string()));
        assert_eq!(topology_pick(Some(&sel), face, None), Ok(("Plate".to_string(), "F3".to_string())));
    }

    fn mm() -> DisplaySystem {
        DisplaySystem::new(fieldcraft_model::units::Preset::MmTonneS)
    }

    /// A number shows its unit in the display system; a vector's components are captioned.
    #[test]
    fn units_follow_the_display_system_and_vector_captions_show() {
        let mpa = drawn("model.material.plasticity", &mm(), json!({"plastic": {"type": "bilinear"}}));
        assert!(mpa.lines().any(|l| l == "MPa"), "{mpa}");
        let si = DisplaySystem::new(fieldcraft_model::units::Preset::MKgS);
        let pa = drawn("model.material.plasticity", &si, json!({"plastic": {"type": "bilinear"}}));
        assert!(pa.lines().any(|l| l == "Pa") && !pa.contains("MPa"), "{pa}");
        let load = drawn("model.load.create", &si, json!({"type": "force"}));
        let lines: Vec<&str> = load.lines().collect();
        assert!(["X", "Y", "Z", "N"].iter().all(|w| lines.contains(w)), "{load}");
    }

    /// A model's unit overrides are picked from the units each quantity is offered in, the
    /// system's own first (#1592).
    #[test]
    fn unit_overrides_are_pickers() {
        assert_eq!(override_quantity("overrides/density"), Some(Quantity::Density));
        assert_eq!((override_quantity("density"), override_quantity("overrides/warp")), (None, None));
        let units = drawn("model.units", &mm(), json!({"system": "mm-t-s-N-MPa", "overrides": {"density": "kg/m³", "energy": "lbf·in"}}));
        let lines: Vec<&str> = units.lines().collect();
        assert!(["kg/m³", "lbf·in", SYSTEM_UNIT].iter().all(|w| lines.contains(w)), "{units}");
    }

    /// A number typed with its own unit is converted into the field's (#1592): steel's density
    /// in kg/m³ into a t/mm³ field, a length in inches into millimetres; text that is no value of
    /// the quantity is not one.
    #[test]
    fn a_value_typed_with_its_unit_is_converted() {
        let t_mm3 = Unit::parse("t/mm³").unwrap();
        let steel = typed_value("7850 kg/m^3", Quantity::Density, &t_mm3, &mm()).unwrap();
        assert!((steel - 7.85e-9).abs() <= 1e-21, "{steel}");
        let g_cm3 = typed_value("7.85 g/cm³", Quantity::Density, &t_mm3, &mm()).unwrap();
        assert!((g_cm3 - 7.85e-9).abs() <= 1e-21, "{g_cm3}");
        let inch = typed_value("2 in", Quantity::Length, &Unit::parse("mm").unwrap(), &mm()).unwrap();
        assert!((inch - 50.8).abs() <= 1e-9, "{inch}");
        assert_eq!(typed_value("7850 MPa", Quantity::Density, &t_mm3, &mm()), None, "another dimension");
        assert_eq!(typed_value("steel", Quantity::Density, &t_mm3, &mm()), None);
    }

    /// A dependent number takes its quantity from the object holding it (#1592): a rotational
    /// spring's stiffness shows, and is typed in, the rotational stiffness unit; a spring along
    /// a translation the translational one.
    #[test]
    fn a_dependent_number_follows_the_object_holding_it() {
        let spring = |dof: u64| json!({"name": "k", "type": "spring", "first": {"set": "n"}, "direction": {"dof": dof}, "stiffness": 1.0});
        let (rot, lin) = (mm().symbol(Quantity::RotationalStiffness).to_string(), mm().symbol(Quantity::Stiffness).to_string());
        assert_ne!(rot, lin);
        let rotational = drawn("model.spring.create", &mm(), spring(4));
        assert!(rotational.lines().any(|l| l == rot) && !rotational.lines().any(|l| l == lin), "{rotational}");
        let translational = drawn("model.spring.create", &mm(), spring(1));
        assert!(translational.lines().any(|l| l == lin) && !translational.lines().any(|l| l == rot), "{translational}");
        let parent = spring(4);
        let q = schema::Dim::SpringStiffness.resolve(Some(&parent), 0).unwrap();
        let typed = typed_value("2 N·m/rad", q, &Unit::parse(&rot).unwrap(), &mm()).unwrap();
        assert!((mm().to_si(q, typed).unwrap() - 2.0).abs() <= 1e-9, "{typed} {rot}");
    }

    /// A density no material has is flagged under its field as it is typed (#1592): 7850 in a
    /// t/mm³ field (kg/m³ meant) is, steel's 7.85e-9 is not.
    #[test]
    fn an_implausible_density_is_flagged_at_entry() {
        let slip = drawn("model.material.create", &mm(), json!({"name": "Steel", "density": 7850.0}));
        assert!(slip.contains("outside the plausible"), "{slip}");
        let steel = drawn("model.material.create", &mm(), json!({"name": "Steel", "density": 7.85e-9}));
        assert!(!steel.contains("outside the plausible"), "{steel}");
        let si = DisplaySystem::new(fieldcraft_model::units::Preset::MKgS);
        assert!(!drawn("model.material.create", &si, json!({"name": "Steel", "density": 7850.0})).contains("outside the plausible"));
    }

    /// A table names each column's unit once, in its heading, so its cells show their numbers whole.
    #[test]
    fn a_tables_units_are_in_its_headings() {
        let table = json!({"conductivity": [[20.0, 53.25], [400.0, 41.75]]});
        let text = drawn("model.material.create", &mm(), json!({"name": "Steel", "temperature_dependent": table}));
        let unit = mm().symbol(Quantity::ThermalConductivity).to_string();
        assert_eq!(text.lines().filter(|l| *l == unit).count(), 1, "{text}");
        assert!(["20", "53.25", "400", "41.75"].iter().all(|n| text.lines().any(|l| l == *n)), "{text}");
    }

    /// Every number of a vector says its own unit: a support's rotations are in rad, not in mm.
    #[test]
    fn rotations_of_a_support_are_in_radians() {
        let values = json!([0, 0, 0, 0.1, 0, 0]);
        let form =
            drawn("model.boundary_condition.create", &mm(), json!({"name": "b", "type": "displacement", "target": {"set": "A"}, "values": values}));
        let count = |unit: &str| form.lines().filter(|l| *l == unit).count();
        assert_eq!((count("mm"), count("rad")), (3, 3), "{form}");
    }

    /// The corners of a block can be read: the list of points has the form's width, its units stand
    /// in the column heads, and a cell holds a coordinate such as -1234.5 whole.
    #[test]
    fn a_list_of_points_shows_its_numbers() {
        let block = json!({"body": "B", "kind": "quad8", "corners": [[-1234.5, 0, 0], [18, 0, 0], [18, 12, 0], [0, 12, 0]], "divisions": [2, 2]});
        let form = drawn("mesh.block", &mm(), block.clone());
        assert!(["X", "Y", "Z", "mm", "-1234.5"].iter().all(|t| form.lines().any(|l| l == *t)), "{form}");
        // Whole: the coordinate's text is drawn without eliding, in the form's own panel width.
        let shapes = drawn_in_panel(&egui::Context::default(), "mesh.block", block.clone());
        let cells: Vec<&egui::epaint::TextShape> = shapes
            .iter()
            .filter_map(|s| if let egui::Shape::Text(t) = s { t.galley.text().contains("-1234.5").then_some(t) } else { None })
            .collect();
        assert!(!cells.is_empty() && cells.iter().all(|t| !t.galley.elided), "the coordinate is cut short");
        let corners = fieldcraft_engine::find_command("mesh.block").and_then(|c| c.form).unwrap().iter().find(|f| f.key == "corners").unwrap();
        let ctx = egui::Context::default();
        let width = crate::context::inner_width();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            ui.allocate_ui(egui::vec2(width, 600.0), |ui| {
                ui.set_max_width(width);
                assert!(stacked(ui, corners, width * LABEL_SHARE));
            });
        });
        out.textures_delta.clear();
    }

    /// Label lists, point lists, multi-choices and number-or-auto are typed fields (#169): a
    /// label list shows its ranges and offers the picked nodes, points show their coordinates,
    /// output choices are checkboxes, the scale an Auto box.
    #[test]
    fn typed_lists_choices_and_auto_show() {
        let probe = drawn("solve.probe", &mm(), json!({"nodes": [1, 2, 3, 7], "at": [[1.5, 0, 0]]}));
        assert!(
            probe.contains("1-3, 7") && probe.contains("Use selection (2 nodes)") && probe.contains("1.5") && probe.contains("Add point"),
            "{probe}"
        );
        assert!(!probe.contains("set in JSON"), "{probe}");
        let step = drawn("model.step.create", &mm(), json!({"name": "S", "procedure": {"type": "static"}, "output": ["stress"]}));
        assert!(step.contains("Reaction force") && step.contains("Heat flux"), "{step}");
        let deformed = drawn("results.deformed", &mm(), json!({"scale": "auto"}));
        assert!(deformed.contains("Auto"), "{deformed}");
    }

    #[test]
    fn path_browse_button_fits_width_and_reports_field() {
        let form = fieldcraft_engine::find_command("deck.read").and_then(|c| c.form).unwrap();
        let ctx = egui::Context::default();
        let mut params = schema::prefill(form, &json!({})).as_object().cloned().unwrap_or_default();
        let names = |_: Collection| Vec::new();
        let touched = BTreeSet::new();
        let width = crate::context::inner_width();
        let mut used = 0.0;
        let mut browse_pos = None;
        let mut clicked = None;
        for frame in 0..4 {
            let events = match (frame, browse_pos) {
                (1, Some(p)) => vec![
                    egui::Event::PointerMoved(p),
                    egui::Event::PointerButton { pos: p, button: egui::PointerButton::Primary, pressed: true, modifiers: Default::default() },
                ],
                (2, Some(p)) => {
                    vec![egui::Event::PointerButton { pos: p, button: egui::PointerButton::Primary, pressed: false, modifiers: Default::default() }]
                }
                _ => Vec::new(),
            };
            let mut out = ctx.run_ui(egui::RawInput { events, ..Default::default() }, |ui| {
                let cx = Context {
                    units: &mm(),
                    names: &names,
                    salt: Id::unique("deck-browse"),
                    touched: &touched,
                    attempted: false,
                    refused: None,
                    problems: &[],
                    picked: Picked::default(),
                    selection: None,
                    browse_path: Some(true),
                    allow_create: true,
                    hidden: &[],
                    chosen: &[],
                };
                ui.vertical(|ui| {
                    ui.set_max_width(width);
                    let outcome = show(ui, &Tokens::get(false), &cx, form, &mut params);
                    used = ui.min_rect().width();
                    if outcome.browse.is_some() {
                        clicked = outcome.browse;
                    }
                });
            });
            out.textures_delta.clear();
            if frame == 0 {
                browse_pos = out.shapes.iter().find_map(|c| match &c.shape {
                    egui::Shape::Text(t) if t.galley.text() == "Browse…" => Some(t.galley.rect.translate(t.pos.to_vec2()).center()),
                    _ => None,
                });
            }
        }
        assert!(used <= width + 0.5, "deck.read with Browse… fits inner width: {used} <= {width}");
        assert!(browse_pos.is_some(), "Browse… button text is drawn");
        assert_eq!(clicked.as_deref(), Some("path"));
    }

    #[test]
    fn create_button_is_hidden_when_allow_create_is_false() {
        let form = fieldcraft_engine::find_command("model.section.create").and_then(|c| c.form).unwrap();
        let ctx = egui::Context::default();
        let draw = |allow_create: bool| {
            let mut params = Map::new();
            let names = |_: Collection| Vec::new();
            let touched = BTreeSet::new();
            let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                let cx = Context {
                    units: &mm(),
                    names: &names,
                    salt: Id::unique(("create-btn", allow_create)),
                    touched: &touched,
                    attempted: false,
                    refused: None,
                    problems: &[],
                    picked: Picked::default(),
                    selection: None,
                    browse_path: None,
                    allow_create,
                    hidden: &[],
                    chosen: &[],
                };
                show(ui, &Tokens::get(false), &cx, form, &mut params);
            });
            out.textures_delta.clear();
            out.shapes
                .iter()
                .filter_map(|c| if let egui::Shape::Text(t) = &c.shape { Some(t.galley.text().to_string()) } else { None })
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert!(draw(true).contains("Create set"));
        assert!(!draw(false).contains("Create set"));
    }

    /// A reference to one that exists already offers no Create button: the New Step form's
    /// Insert before opens no second New Step form (#1588), while its other references keep theirs.
    #[test]
    fn a_reference_to_an_existing_one_offers_no_create_button() {
        let form = fieldcraft_engine::find_command("model.step.create").and_then(|c| c.form).unwrap();
        let before = form.iter().find(|f| f.key == "before").unwrap();
        assert!(before.existing && matches!(before.kind, Kind::Ref(Collection::Step)));
        let (_, _, texts) = edit(form, json!({"name": "Load", "procedure": {"type": "static"}}), None, None);
        assert!(!texts.iter().any(|t| t.to_lowercase().starts_with("create step")), "{texts:?}");
        let section = fieldcraft_engine::find_command("model.section.create").and_then(|c| c.form).unwrap();
        assert!(section.iter().all(|f| !f.existing), "a section's set and material can still be made from its form");
    }

    /// `fields` drawn from `params` frame after frame at the context panel's width, clicking each
    /// of `clicks` in turn: a drawn text, or a kit registry handle (`dialog:…`). Returns the
    /// parameters after and the texts of the last frame.
    fn drive(fields: &'static [Field], params: Value, clicks: &[&str]) -> (Value, Vec<String>) {
        drive_in(&egui::Context::default(), fields, params, clicks)
    }

    /// [`drive`] in `ctx`, whose memory outlives it.
    fn drive_in(ctx: &egui::Context, fields: &'static [Field], params: Value, clicks: &[&str]) -> (Value, Vec<String>) {
        const FRAMES_TO_FIND: usize = 4;
        let mut params = params.as_object().cloned().unwrap_or_default();
        let names = |_: Collection| Vec::new();
        let touched = BTreeSet::new();
        let pointer = |p: egui::Pos2, pressed: bool| egui::Event::PointerButton {
            pos: p,
            button: egui::PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        let mut frame = |events: Vec<egui::Event>| {
            let raw = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1280.0, 800.0))),
                events,
                ..Default::default()
            };
            let mut out = ctx.run_ui(raw, |ui| {
                solidcraft_ui_registry::clear_handles();
                let cx = Context {
                    units: &mm(),
                    names: &names,
                    salt: Id::unique("t"),
                    touched: &touched,
                    attempted: false,
                    refused: None,
                    problems: &[],
                    picked: Picked::default(),
                    selection: None,
                    browse_path: None,
                    allow_create: true,
                    hidden: &[],
                    chosen: &[],
                };
                ui.vertical(|ui| {
                    ui.set_max_width(crate::context::inner_width());
                    show(ui, &Tokens::get(false), &cx, fields, &mut params);
                });
            });
            out.textures_delta.clear();
            out.shapes
                .iter()
                .filter_map(|c| {
                    if let egui::Shape::Text(t) = &c.shape {
                        Some((t.galley.text().to_string(), t.galley.rect.translate(t.pos.to_vec2()).center()))
                    } else {
                        None
                    }
                })
                .collect::<Vec<_>>()
        };
        let mut texts = frame(Vec::new());
        for click in clicks {
            let mut at = None;
            for _ in 0..FRAMES_TO_FIND {
                at = solidcraft_ui_registry::handle_at(click).or_else(|| texts.iter().find(|(t, _)| t == click).map(|(_, p)| *p));
                if at.is_some() {
                    break;
                }
                texts = frame(Vec::new());
            }
            let Some(p) = at else { panic!("no `{click}` to click in {texts:?}") };
            frame(vec![egui::Event::PointerMoved(p), pointer(p, true)]);
            frame(vec![pointer(p, false)]);
            texts = frame(Vec::new());
        }
        (Value::Object(params), texts.into_iter().map(|(t, _)| t).collect())
    }

    /// The material form is short: the elastic fields and "+ Add behaviour", no checkbox per
    /// behaviour; picking one adds its section prefilled, its × removes it.
    #[test]
    fn behaviours_are_added_one_at_a_time() {
        let form = fieldcraft_engine::find_command("model.material.create").and_then(|c| c.form).unwrap();
        let start = json!({"name": "Steel", "elastic": {"type": "isotropic"}});
        let (_, texts) = drive(form, start.clone(), &[]);
        let behaviours: Vec<&str> = form.iter().filter(|f| !f.adds.is_empty()).map(|f| f.label).collect();
        assert!(behaviours.contains(&"Plasticity") && behaviours.len() > 1, "{behaviours:?}");
        for shown in ["Young's modulus", "Poisson's ratio", "Density", "+ Add behaviour"] {
            assert!(texts.iter().any(|t| t == shown), "{shown} missing from {texts:?}");
        }
        let boxes = solidcraft_ui_registry::rects("dialog:checkbox:");
        for label in &behaviours {
            assert!(!texts.iter().any(|t| t == label), "{label} drawn before it is added: {texts:?}");
            assert!(!boxes.iter().any(|(n, _)| n == &format!("dialog:checkbox:{label}")), "{label} is a checkbox");
        }

        let (added, texts) = drive(form, start.clone(), &["+ Add behaviour", "Plasticity"]);
        let plastic = form.iter().find(|f| f.key == "plastic").unwrap();
        let prefilled = schema::prefill(&[Field { required: true, ..*plastic }], &json!({}));
        assert_eq!(added.get("plastic"), prefilled.get("plastic"), "{added}");
        assert!(prefilled.get("plastic").is_some_and(|p| p.get("type").is_some()), "{prefilled}");
        assert!(texts.iter().any(|t| t == "Plasticity") && texts.iter().any(|t| t == "Yield stress"), "{texts:?}");
        assert!(texts.iter().any(|t| t == "+ Add behaviour"), "the other behaviours stay on the link: {texts:?}");

        let (removed, texts) = drive(form, added, &["dialog:section:plastic:remove"]);
        assert!(removed.get("plastic").is_none(), "{removed}");
        assert!(!texts.iter().any(|t| t == "Plasticity"), "{texts:?}");
    }

    /// An optional group without a word keeps its checkbox heading.
    #[test]
    fn groups_without_a_word_keep_their_checkbox() {
        const INNER: &[Field] = &[schema::num("x", "X", schema::Dim::None)];
        const OPTIONAL: &[Field] = &[schema::group("extra", "Extra", INNER)];
        let (_, texts) = drive(OPTIONAL, json!({}), &[]);
        assert!(texts.iter().any(|t| t == "Extra") && !texts.iter().any(|t| t.starts_with("+ Add")), "{texts:?}");
        let (after, _) = drive(OPTIONAL, json!({}), &["Extra"]);
        assert_eq!(after, json!({"extra": {}}));
    }

    /// A choice with a default shows it while unset and grows no extra row; an optional one
    /// without a default offers to be left unset by its hint, never as "(default)".
    #[test]
    fn a_choice_grows_no_default_row() {
        const OPTIONS: &[(&str, &str)] = &[("auto", "Automatic"), ("mapped", "Mapped")];
        let with = schema::choice("method", "Method", OPTIONS).def("\"auto\"");
        assert_eq!(choice_rows(&with, OPTIONS, None), ("Automatic", vec!["Automatic", "Mapped"]));
        assert_eq!(choice_rows(&with, OPTIONS, Some("mapped")), ("Mapped", vec!["Automatic", "Mapped"]));
        let without = schema::choice("method", "Method", OPTIONS).hint("the part's own");
        assert_eq!(choice_rows(&without, OPTIONS, None), ("the part's own", vec!["Automatic", "Mapped", "the part's own"]));
        let hex = fieldcraft_engine::find_command("mesh.hex.generate").and_then(|c| c.form).and_then(|f| f.iter().find(|f| f.key == "method"));
        let Some(Kind::Choice(options)) = hex.map(|f| f.kind) else { panic!("the hex method") };
        let (_, rows) = choice_rows(hex.unwrap(), options, None);
        assert_eq!(rows, ["Automatic", "Extrude", "Sweep", "Revolve", "Mapped", "Decompose"]);
    }

    /// An exactly-one-of group is one row of options, then the chosen field alone; choosing
    /// another drops the others' values, and a flag's option turns it on.
    #[test]
    fn one_of_fields_are_a_row_of_options() {
        let form = |id: &str| fieldcraft_engine::find_command(id).and_then(|c| c.form).unwrap();
        let count = |texts: &[String], word: &str| texts.iter().filter(|t| *t == word).count();

        let set = form("assembly.instance.set");
        let (_, texts) = drive(set, json!({"name": "S", "component": "Bolt"}), &[]);
        assert!(count(&texts, "Set of") == 1 && count(&texts, "Instance") == 1 && count(&texts, "Component") == 2, "{texts:?}");
        let (after, texts) = drive(set, json!({"name": "S", "component": "Bolt"}), &["Instance"]);
        assert_eq!(after, json!({"name": "S"}));
        assert!(count(&texts, "Instance") == 2 && count(&texts, "Component") == 1, "{texts:?}");

        let extrude = form("mesh.hex.extrude");
        let (_, texts) = drive(extrude, json!({}), &[]);
        assert!(count(&texts, "Normal") == 1 && count(&texts, "Direction") == 1, "Normal lit, no field under it: {texts:?}");
        let (after, texts) = drive(extrude, json!({"normal": true}), &["Direction"]);
        assert!(after.get("normal").is_none() && count(&texts, "Direction") == 2, "{after} {texts:?}");
        let (after, _) = drive(extrude, json!({"direction": [0, 0, 1]}), &["Normal"]);
        assert_eq!(after, json!({"normal": true}));
        let (after, texts) = drive(extrude, json!({"layers": 4}), &["Size"]);
        assert!(after.get("layers").is_none() && count(&texts, "Size") == 2, "{after} {texts:?}");

        let (after, texts) = drive(form("mesh.seed.edge"), json!({"count": 4}), &["Size"]);
        assert!(after.get("count").is_none() && count(&texts, "Divide by") == 1 && count(&texts, "Size") == 2, "{after} {texts:?}");
    }

    /// An option chosen in a one-of group with its field still empty makes Run wait for it; a
    /// group nothing was chosen in, a flag's option, or one whose empty field is automatic (the
    /// default size), waits for nothing.
    #[test]
    fn a_chosen_option_waits_for_its_value() {
        let extrude = fieldcraft_engine::find_command("mesh.hex.extrude").and_then(|c| c.form).unwrap();
        let ctx = egui::Context::default();
        let waits = |p: &Value| {
            let mut out = None;
            let mut frame = ctx.run_ui(egui::RawInput::default(), |ui| out = one_of_waits(ui, Id::unique("t"), extrude, p.as_object().unwrap()));
            frame.textures_delta.clear();
            out
        };
        assert_eq!(waits(&json!({})), None, "nothing chosen yet");
        let (after, _) = drive_in(&ctx, extrude, json!({}), &["Direction"]);
        assert_eq!(waits(&after), Some("Give the direction.".to_string()));
        assert_eq!(waits(&json!({"direction": [0, 0, 1]})), None);
        let (after, _) = drive_in(&ctx, extrude, json!({"direction": [0, 0, 1]}), &["Normal"]);
        assert_eq!(waits(&after), None, "a flag's option is its value");
        let (after, _) = drive_in(&ctx, extrude, after, &["Size"]);
        assert_eq!(waits(&after), None, "the automatic size");
        let (after, _) = drive_in(&ctx, extrude, after, &["Layers"]);
        assert_eq!(waits(&after), Some("Give the layers.".to_string()));
    }

    /// Open Design's Model is a row: Keep and New both show.
    #[test]
    fn open_design_keeps_or_starts_a_model_in_a_row() {
        let shown = drawn("geometry.open", &mm(), json!({}));
        assert!(shown.lines().any(|l| l == "Keep") && shown.lines().any(|l| l == "New"), "{shown}");
    }

    #[test]
    fn fluid_region_boundary_rows_render_when_absent_and_take_selection() {
        let fields = fieldcraft_engine::find_command("model.fluid_region.edit").and_then(|c| c.form).unwrap();
        let shown = drawn("model.fluid_region.edit", &mm(), json!({"name": "Wake", "boundaries": [{"condition": {"type": "wall"}}]}));
        assert!(shown.contains("+ Add") && shown.contains("Use selection (0 faces)"), "{shown}");

        let (after_add, changed, _) = edit(fields, json!({"name": "Wake", "boundaries": [{"condition": {"type": "wall"}}]}), None, Some("+ Add"));
        assert!(changed);
        assert_eq!(after_add["boundaries"][0]["faces"], json!([{}]));

        let mut sel = crate::selection::Selection::default();
        sel.apply(
            [crate::selection::Item::Geometry(fieldcraft_model::GeometryRef::face("Wake", "F1:left").unwrap())],
            crate::selection::Mode::Replace,
        );
        let (after_sel, changed, _) =
            edit(fields, json!({"name": "Wake", "boundaries": [{"condition": {"type": "wall"}}]}), Some(&sel), Some("Use selection (1 face)"));
        assert!(changed);
        assert_eq!(after_sel["boundaries"][0]["faces"], json!([{"body": "Wake", "face": "F1:left"}]));

        // Selecting an already-present face disables Add selection and makes no change.
        let (after_dup, changed_dup, texts_dup) = edit(fields, after_sel.clone(), Some(&sel), Some("Add selection (0 faces)"));
        assert!(!changed_dup);
        assert_eq!(after_dup, after_sel);
        assert!(texts_dup.iter().any(|t| t == "Add selection (0 faces)"), "{texts_dup:?}");

        // Selecting a new face on a populated list appends it without dropping the existing entry.
        sel.apply(
            [crate::selection::Item::Geometry(fieldcraft_model::GeometryRef::face("Wake", "F2:right").unwrap())],
            crate::selection::Mode::Replace,
        );
        let (after_add_sel, changed_add_sel, _) = edit(fields, after_sel, Some(&sel), Some("Add selection (1 face)"));
        assert!(changed_add_sel);
        assert_eq!(after_add_sel["boundaries"][0]["faces"], json!([{"body": "Wake", "face": "F1:left"}, {"body": "Wake", "face": "F2:right"}]));

        // Selecting more faces than `max` disables Use selection and leaves the field unchanged.
        const CAPPED: &[Field] = &[schema::rows_up_to(
            "faces",
            "Faces",
            &[schema::reference("body", "Body", Collection::Body).req(), schema::topology("face", "Face", schema::Side3::Face, "body").req()],
            1,
        )
        .req()];
        let mut two = crate::selection::Selection::default();
        two.apply(
            [
                crate::selection::Item::Geometry(fieldcraft_model::GeometryRef::face("Wake", "F1:left").unwrap()),
                crate::selection::Item::Geometry(fieldcraft_model::GeometryRef::face("Wake", "F2:right").unwrap()),
            ],
            crate::selection::Mode::Replace,
        );
        let (after_cap, changed_cap, texts_cap) = edit(CAPPED, json!({}), Some(&two), Some("Use selection (2 faces)"));
        assert!(!changed_cap);
        assert_eq!(after_cap, json!({}));
        assert!(texts_cap.iter().any(|t| t == "Use selection (2 faces)"), "{texts_cap:?}");
    }
}
