//! Form field widgets: a labelled row, a number field that keeps what is being typed until it
//! is a number, a drop-down, a text field. The controls are the UI kit's (its fields, drop-down
//! and help icon, at its row height); what is FieldCraft's own is the row's label column: a long
//! label wraps inside it onto two lines, after it the required mark, so a form shows every label
//! whole and says which fields it needs.
//!
//! [`row`] is a deliberate fork of `kit::row`, which truncates its label to one line and has no
//! required mark. Moving both into the kit is requested upstream (SolidCraft); once `kit::row`
//! wraps and marks required fields, this row goes and the forms use the kit's.

use egui::{Color32, Id, RichText, Ui, vec2};
use solidcraft_ui_kit as kit;
use solidcraft_ui_kit::BackingTooltipExt as _;

/// Widths and colours of a form.
#[derive(Clone, Copy, Debug)]
pub struct Style {
    /// The label column.
    pub label_width: f32,
    pub dim: Color32,
    pub error: Color32,
    /// The mark of a required field.
    pub required: Color32,
}

/// The room the marks after a label take: the required `*` and the kit's help icon.
pub fn marks_width(required: bool, help: bool) -> f32 {
    MARK_GAP + if required { STAR_W } else { 0.0 } + if help { HELP_W } else { 0.0 }
}

/// Between a label and its marks.
const MARK_GAP: f32 = 2.0;
/// The required mark.
const STAR_W: f32 = 9.0;
/// The help icon and the space before it.
const HELP_W: f32 = 17.0;
/// A label longer than its column wraps onto this many lines (labels are short phrases).
pub const LABEL_LINES: usize = 2;

/// The font of a row's label.
pub fn label_font(ui: &Ui) -> egui::FontId {
    egui::TextStyle::Body.resolve(ui.style())
}

/// The width of `label` on one line, with its marks: what a label column needs to show it whole.
pub fn label_width(ui: &Ui, label: &str, required: bool, help: bool) -> f32 {
    crate::elide::width(ui, label, &label_font(ui)).ceil() + marks_width(required, help)
}

/// `label` laid out in a column `wrap` wide, on at most [`LABEL_LINES`] lines (elided past them).
pub fn label_galley(ui: &Ui, label: &str, color: Color32, wrap: f32) -> std::sync::Arc<egui::Galley> {
    let mut job = egui::text::LayoutJob::simple(label.to_string(), label_font(ui), color, wrap.max(0.0));
    job.wrap.max_rows = LABEL_LINES;
    ui.painter().layout_job(job)
}

/// A row: `label` (with a mark when `required`, and the kit's help icon when there is `help`) in
/// the label column, in the kit's label colour, then `add`, a kit row high. A label wider than the
/// column wraps onto [`LABEL_LINES`] lines; the marks always follow it inside the column.
/// Hovering the label or the icon shows the label and `help`.
pub fn row<R>(ui: &mut Ui, s: &Style, label: &str, required: bool, help: &str, add: impl FnOnce(&mut Ui) -> R) -> R {
    pictured_row(ui, s, label, required, help, "", add)
}

/// What the kit's hover text does besides showing it: `response`'s accessibility node gets `text`
/// as its description, so a screen reader says the help of a label whose tip is drawn (a picture
/// above its words) as it says a plain label's.
fn describe(response: &egui::Response, text: &str) {
    if response.ctx.has_accesskit_node(response.id) {
        response.ctx.accesskit_node_builder(response.id, |node| {
            if node.description().is_none() {
                node.set_description(text);
            }
        });
    }
}

/// A [`row`] whose help shows the picture named `picture` ([`crate::pictures`]; none when empty):
/// above the words on hovering the label, and in a tip of its own beside the kit's on hovering the
/// icon, whose words are the kit's to draw. A click on the icon opens the kit's words alone.
pub fn pictured_row<R>(ui: &mut Ui, s: &Style, label: &str, required: bool, help: &str, picture: &str, add: impl FnOnce(&mut Ui) -> R) -> R {
    ui.horizontal(|ui| {
        let ink = solidcraft_theme::Tokens::get().dialog_label;
        let galley = label_galley(ui, label, ink, s.label_width - marks_width(required, !help.is_empty()));
        let (rect, response) = ui.allocate_exact_size(vec2(s.label_width, galley.size().y.max(kit::row_height())), egui::Sense::hover());
        let text_rect = egui::Align2::LEFT_CENTER.anchor_size(rect.left_center(), galley.size());
        let tip = if help.is_empty() { label.to_string() } else { format!("{label}\n{help}") };
        response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Label, true, label));
        if picture.is_empty() {
            response.backing_on_hover_text(&tip);
        } else {
            describe(&response, &tip);
            response.backing_on_hover_ui(|ui| {
                crate::pictures::show(ui, picture);
                ui.label(tip.as_str());
            });
        }
        // The marks sit after the label's last line.
        let last = galley.rows.last().map_or(egui::Rect::ZERO, |r| r.rect());
        let mark_y = text_rect.top() + last.center().y;
        let mut x = text_rect.left() + last.right() + MARK_GAP;
        ui.painter().galley(text_rect.min, galley, ink);
        if required {
            let star = egui::Rect::from_min_size(egui::pos2(x, mark_y - 7.0), vec2(STAR_W, 14.0));
            ui.painter().text(egui::pos2(x, mark_y), egui::Align2::LEFT_CENTER, "*", label_font(ui), s.required);
            ui.interact(star, ui.scope_id().with("required"), egui::Sense::hover()).backing_on_hover_text("Required");
            x += STAR_W;
        }
        if !help.is_empty() {
            let mark = egui::Rect::from_center_size(egui::pos2(x + HELP_W / 2.0, mark_y), vec2(HELP_W - MARK_GAP, HELP_W - MARK_GAP));
            // In the label column already allocated: a child of its own, so the row's field keeps
            // its place.
            let mut mark_ui =
                ui.new_child(egui::UiBuilder::new().max_rect(mark).layout(egui::Layout::centered_and_justified(egui::Direction::LeftToRight)));
            let icon = kit::help_icon(&mut mark_ui, &tip);
            if !picture.is_empty() {
                icon.backing_on_hover_ui(|ui| crate::pictures::show(ui, picture));
            }
        }
        add(ui)
    })
    .inner
}

/// A message under a field, aligned with the fields, at the kit's caption size.
pub fn note(ui: &mut Ui, s: &Style, text: &str, color: Color32) {
    let size = solidcraft_theme::Tokens::get().font_caption;
    ui.horizontal(|ui| {
        ui.add_space(s.label_width + ui.spacing().item_spacing.x);
        ui.add(egui::Label::new(RichText::new(text).size(size).color(color)).wrap());
    });
}

/// What a number field did this frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NumberEdit {
    Unchanged,
    /// A new value; `None` when the field was emptied.
    Set(Option<f64>),
    /// What is typed is not a number (yet); the value is unchanged.
    Invalid,
}

/// The typed text of a field and the value and unit it was typed over: kept while both stay the
/// same, so a half-typed `1e-` survives frames and an outside change (undo, the JSON view, a new
/// unit picked in Settings) replaces it.
#[derive(Clone, Debug, Default)]
struct Draft {
    text: String,
    over: Option<f64>,
    unit: Option<String>,
}

/// A number field: shows `value` (or the typed text), greys `hint` when empty, and reports a new
/// value only when the text is a finite number (or empty), its signs typed as either minus
/// ([`keyboard_minus`]). `integer` refuses fractions. `id` is the
/// field's own (unique in the form, and differing between forms): it keys both the typed text and
/// the widget, so focus and typing never move to another form's field at the same place.
pub fn number(ui: &mut Ui, id: Id, value: Option<f64>, hint: &str, integer: bool, width: f32, unit: Option<&str>) -> NumberEdit {
    number_typed(ui, id, value, hint, integer, width, unit, &|_| None)
}

/// A [`number`] that also takes a value typed with its own unit (`7850 kg/m³` in a t/mm³ field):
/// `typed` reads such text into the field's unit, `None` when it is not one.
#[allow(clippy::too_many_arguments)]
pub fn number_typed(
    ui: &mut Ui,
    id: Id,
    value: Option<f64>,
    hint: &str,
    integer: bool,
    width: f32,
    unit: Option<&str>,
    typed: &dyn Fn(&str) -> Option<f64>,
) -> NumberEdit {
    let shown = |v: Option<f64>| v.map(format_number).unwrap_or_default();
    // `210 GPa` typed in an MPa field holds 210000; once Settings shows pressure in GPa, that
    // text no longer reads as the value held, so a unit change starts the text afresh (#1592).
    let mut draft = ui.data(|d| d.get_temp::<Draft>(id)).filter(|d| d.over == value && d.unit.as_deref() == unit).unwrap_or_else(|| Draft {
        text: shown(value),
        over: value,
        unit: unit.map(str::to_string),
    });
    let parse = |t: &str| -> Option<Option<f64>> {
        let t = &keyboard_minus(t.trim());
        if t.is_empty() {
            return Some(None);
        }
        let x = t.parse::<f64>().ok().or_else(|| typed(t)).filter(|x| x.is_finite())?;
        (!integer || x.fract() == 0.0).then_some(Some(x))
    };
    let bad = parse(&draft.text).is_none();
    // The kit's editor, keyed by `id`, in the error colours while the text is not a number.
    let r = match unit {
        Some(unit) => unit_editor(ui, id, &mut draft.text, hint, bad, width, unit),
        None => editor(ui, id, &mut draft.text, hint, bad, width),
    };
    let out = if r.changed() {
        match parse(&draft.text) {
            Some(v) => {
                draft.over = v;
                NumberEdit::Set(v)
            }
            None => NumberEdit::Invalid,
        }
    } else if bad {
        NumberEdit::Invalid
    } else {
        NumberEdit::Unchanged
    };
    ui.data_mut(|d| d.insert_temp(id, draft));
    out
}

/// `text` with the minus sign (U+2212) the panels write numbers with as the keyboard's hyphen
/// where it is a number's sign: before the number and in its exponent. Any other stays, so what is
/// no number with a hyphen is none with a minus either.
fn keyboard_minus(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        let mut before = out.chars().rev();
        let sign = match before.next() {
            None => true,
            Some('e' | 'E') => before.next().is_some_and(|c| c.is_ascii_digit() || c == '.'),
            Some(_) => false,
        };
        out.push(if c == '−' && sign { '-' } else { c });
    }
    out
}

/// A number as typed: integers without a fraction, others in their shortest round-trip form.
pub fn format_number(x: f64) -> String {
    if x.fract() == 0.0 && x.abs() < 1e15 {
        format!("{}", x as i64)
    } else {
        serde_json::Number::from_f64(x).map_or_else(|| x.to_string(), |n| n.to_string())
    }
}

/// `add` in a box `width` wide and a kit row high, left to right.
fn sized<R>(ui: &mut Ui, width: f32, add: impl FnOnce(&mut Ui) -> R) -> R {
    ui.allocate_ui_with_layout(vec2(width.max(0.0), kit::row_height()), egui::Layout::left_to_right(egui::Align::Center), add).inner
}

/// A drop-down of `options` (labels), the kit's; returns the index picked this frame.
pub fn combo(ui: &mut Ui, id: Id, selected: &str, options: &[&str], width: f32) -> Option<usize> {
    let mut picked = None;
    kit::bounded_dropdown_menu(ui, id, selected, width, |ui| {
        for (i, o) in options.iter().enumerate() {
            if ui.selectable_label(*o == selected, *o).clicked() {
                picked = Some(i);
            }
        }
    });
    picked
}

/// A one-line text field (the kit's editor) keyed by `id` (see [`number`]), in the error colours
/// while `bad`; its response.
pub fn checked_text(ui: &mut Ui, id: Id, value: &mut String, hint: &str, bad: bool, width: f32) -> egui::Response {
    editor(ui, id, value, hint, bad, width)
}

/// The kit's editor `width` wide with `hint` as its placeholder when the hint fits it whole;
/// a longer hint is not cut: the field shows none and says it on hover.
fn editor(ui: &mut Ui, id: Id, value: &mut String, hint: &str, bad: bool, width: f32) -> egui::Response {
    let t = solidcraft_theme::Tokens::get();
    // The editor's text is the kit's monospaced label font, inset at both sides.
    let room = width - 2.0 * (t.form_inset + t.space_4);
    let fits = crate::elide::width(ui, hint, &egui::FontId::monospace(t.font_label)) <= room;
    let r = sized(ui, width, |ui| kit::cell_editor(ui, id, value, if fits { hint } else { "" }, bad));
    if fits || hint.is_empty() { r } else { r.backing_on_hover_text(hint) }
}

/// A number cell with `unit` inside its right end, in the muted colour; the typed text keeps
/// clear of the unit. The look is the kit's cell tokens (fill, border, focus, error, radius, inset).
fn unit_editor(ui: &mut Ui, id: Id, value: &mut String, hint: &str, bad: bool, width: f32, unit: &str) -> egui::Response {
    let t = solidcraft_theme::Tokens::get();
    // The kit's cell inset, so a number with a unit starts where a plain number does.
    let inset = t.form_inset;
    let unit_font = egui::FontId::proportional(t.font_label);
    let unit_w = crate::elide::width(ui, unit, &unit_font).ceil();
    let reserve = unit_w + t.space_4;
    let room = width - 2.0 * inset - reserve;
    let fits = crate::elide::width(ui, hint, &egui::FontId::monospace(t.font_label)) <= room;
    let (fill, ink) = if bad { (t.form_error_fill, t.form_error) } else { (t.input_fill(), t.form_ink) };
    let margin = egui::Margin { left: inset as i8, right: (inset + reserve).round().min(127.0) as i8, top: 0, bottom: 0 };
    let r = sized(ui, width, |ui| {
        let edit = egui::TextEdit::singleline(value)
            .id(id)
            .font(egui::FontId::monospace(t.font_label))
            .hint_text(if fits { hint } else { "" })
            .text_color(ink)
            .clip_text(true)
            // The value sits on the row's middle, where the unit is painted.
            .align(egui::Align2::LEFT_CENTER)
            .frame(egui::Frame::NONE.inner_margin(margin).fill(fill).corner_radius(t.control_radius));
        ui.add_sized(vec2(ui.available_width(), kit::row_height()), edit)
    });
    let stroke = if bad {
        egui::Stroke::new(1.0, t.form_error)
    } else if r.has_focus() {
        egui::Stroke::new(1.5, solidcraft_theme::TabAccent::number_focus_color(ui))
    } else {
        egui::Stroke::new(1.0, if r.hovered() { t.control_border.lerp_to_gamma(t.form_dim, 0.35) } else { t.control_border })
    };
    ui.painter().rect_stroke(r.rect, t.control_radius, stroke, egui::StrokeKind::Inside);
    let at = egui::pos2(r.rect.right() - inset, r.rect.center().y);
    ui.painter().text(at, egui::Align2::RIGHT_CENTER, unit, unit_font, t.text_dim);
    if fits || hint.is_empty() { r } else { r.backing_on_hover_text(hint) }
}

/// A one-line text field (the kit's editor) with a greyed hint, keyed by `id` (see [`number`]); true
/// when it changed.
pub fn text(ui: &mut Ui, id: Id, value: &mut String, hint: &str, width: f32) -> bool {
    checked_text(ui, id, value, hint, false, width).changed()
}

/// Labels as typed: runs of consecutive labels as `a-b`, the rest by commas ("1-5, 8, 10-12").
pub fn format_labels(labels: &[u64]) -> String {
    let mut out: Vec<String> = Vec::new();
    let mut i = 0;
    while let Some(&a) = labels.get(i) {
        let mut j = i;
        while labels.get(j + 1).is_some_and(|&n| Some(n) == labels.get(j).and_then(|m| m.checked_add(1))) {
            j += 1;
        }
        let b = labels.get(j).copied().unwrap_or(a);
        out.push(match j - i {
            0 => a.to_string(),
            1 => format!("{a}, {b}"),
            _ => format!("{a}-{b}"),
        });
        i = j + 1;
    }
    out.join(", ")
}

/// Labels typed as numbers and `a-b` ranges, separated by commas or spaces, in the order typed;
/// `None` when something is not a label from 1, or when there would be more than `max`.
pub fn parse_labels(text: &str, max: usize) -> Option<Vec<u64>> {
    let mut out = Vec::new();
    for part in text.split(|c: char| c == ',' || c.is_whitespace()).filter(|p| !p.is_empty()) {
        let (a, b) = match part.split_once('-') {
            Some((a, b)) => (a.parse::<u64>().ok()?, b.parse::<u64>().ok()?),
            None => {
                let n = part.parse::<u64>().ok()?;
                (n, n)
            }
        };
        // Against what room is left, so no range, however long, overflows the count or is expanded.
        if a == 0 || b < a || b - a >= (max as u64).saturating_sub(out.len() as u64) {
            return None;
        }
        out.extend(a..=b);
    }
    Some(out)
}

/// Element faces or edges as typed: `element:side`, runs of consecutive elements with the same
/// side as `a-b:side` ("1-5:3, 8:1").
pub fn format_sides(sides: &[(u64, u64)]) -> String {
    let mut out: Vec<String> = Vec::new();
    let mut i = 0;
    while let Some(&(a, side)) = sides.get(i) {
        let mut j = i;
        while sides.get(j + 1).is_some_and(|&(n, s)| s == side && Some(n) == sides.get(j).and_then(|(m, _)| m.checked_add(1))) {
            j += 1;
        }
        let b = sides.get(j).map_or(a, |(n, _)| *n);
        out.push(match j - i {
            0 => format!("{a}:{side}"),
            1 => format!("{a}:{side}, {b}:{side}"),
            _ => format!("{a}-{b}:{side}"),
        });
        i = j + 1;
    }
    out.join(", ")
}

/// Element faces or edges typed as `element:side` or `a-b:side`, separated by commas or spaces;
/// `None` when an element is not a label from 1, a side not 1–255, or there would be more than
/// `max`.
pub fn parse_sides(text: &str, max: usize) -> Option<Vec<(u64, u64)>> {
    let mut out = Vec::new();
    for part in text.split(|c: char| c == ',' || c.is_whitespace()).filter(|p| !p.is_empty()) {
        let (elements, side) = part.split_once(':')?;
        let side = side.parse::<u64>().ok().filter(|s| (1..=u64::from(u8::MAX)).contains(s))?;
        let labels = parse_labels(elements, max.saturating_sub(out.len()))?;
        if labels.is_empty() {
            return None;
        }
        out.extend(labels.into_iter().map(|e| (e, side)));
    }
    Some(out)
}

/// A short label before a field ("X"), dim, at the row labels' size and centred on the field.
pub fn caption(ui: &mut Ui, s: &Style, text: &str) {
    let font = label_font(ui);
    let width = crate::elide::width(ui, text, &font).ceil();
    ui.add_sized(vec2(width, kit::row_height()), egui::Label::new(RichText::new(text).font(font).color(s.dim)));
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pictured row's label is described to a screen reader by its help, as a plain row's is.
    #[test]
    fn a_pictured_rows_label_is_described_by_its_help() {
        crate::theme::install_look();
        let ctx = egui::Context::default();
        ctx.enable_accesskit();
        let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(400.0, 300.0))), ..Default::default() };
        let out = ctx.run_ui(raw, |ui| {
            let s = crate::form::style(&crate::theme::Tokens::get(true), 120.0);
            row(ui, &s, "Plain", false, "Its help", |_| ());
            pictured_row(ui, &s, "Pictured", false, "Its help", "grid.cell_size", |_| ());
        });
        // The description of the label's node, as the frame hands it to the platform (a label's text is its node's value).
        let described = |label: &str| {
            let mut nodes = out.platform_output.accesskit_update.iter().flat_map(|update| update.nodes.iter().map(|(_, node)| node));
            nodes
                .find(|node| node.role() == egui::accesskit::Role::Label && node.label().or(node.value()) == Some(label))
                .and_then(|node| node.description().map(str::to_string))
        };
        assert_eq!(described("Plain").as_deref(), Some("Plain\nIts help"));
        assert_eq!(described("Pictured").as_deref(), Some("Pictured\nIts help"));
    }

    /// A number field draws its unit inside its own rect, right of the typed value.
    #[test]
    fn a_number_field_holds_its_unit() {
        crate::theme::install_look();
        let ctx = egui::Context::default();
        let mut field = egui::Rect::NOTHING;
        let shapes = crate::components::test_support::frame(&ctx, 400.0, Vec::new(), |ui| {
            let id = Id::unique("field");
            number(ui, id, Some(12.0), "", false, 160.0, Some("mm"));
            field = ui.min_rect();
        });
        let text = |s: &str| {
            crate::components::test_support::flat(&shapes).into_iter().find_map(|sh| match sh {
                egui::Shape::Text(t) if t.galley.text() == s => Some(t.galley.rect.translate(t.pos.to_vec2())),
                _ => None,
            })
        };
        let (unit, value) = (text("mm"), text("12"));
        let (Some(unit), Some(value)) = (unit, value) else { panic!("unit {unit:?} value {value:?}") };
        assert!(field.contains_rect(unit), "{unit:?} in {field:?}");
        assert!(value.right() <= unit.left(), "{value:?} left of {unit:?}");
    }

    /// Only a number's own signs are rewritten: the one before it and its exponent's.
    #[test]
    fn a_minus_is_a_hyphen_where_a_sign_goes() {
        for (text, read) in [
            ("−2.5", "-2.5"),
            ("1e−3", "1e-3"),
            ("−4.000E−7", "-4.000E-7"),
            ("−.5", "-.5"),
            ("1.e−", "1.e-"),
            ("−3 mm", "-3 mm"),
            ("-4e-7", "-4e-7"),
            ("", ""),
        ] {
            assert_eq!(keyboard_minus(text), read);
        }
        for kept in ["5−3", "1−", "e−3", "−−2", "2 −3"] {
            assert!(keyboard_minus(kept).contains('−'), "{kept}");
            assert!(keyboard_minus(kept).parse::<f64>().is_err(), "{kept}");
        }
    }

    /// Text put into a number field with the minus sign the panels show gives the value the
    /// hyphen gives, and what is no number stays invalid (#1920).
    #[test]
    fn a_number_field_takes_the_minus_the_panels_show() {
        crate::theme::install_look();
        let put = |text: &str, integer: bool, unit: Option<&str>| {
            let ctx = egui::Context::default();
            let id = Id::unique("x");
            let mut out = NumberEdit::Unchanged;
            crate::components::test_support::frame(&ctx, 400.0, Vec::new(), |ui| {
                number(ui, id, None, "", integer, 160.0, unit);
            });
            ctx.memory_mut(|m| m.request_focus(id));
            crate::components::test_support::frame(&ctx, 400.0, vec![egui::Event::Paste(text.into())], |ui| {
                out = number(ui, id, None, "", integer, 160.0, unit);
            });
            out
        };
        for unit in [None, Some("mm")] {
            for (text, value) in [("−2.5", -2.5), ("1e−3", 1e-3), ("-4e-7", -4e-7), ("−4.000e−7", -4e-7), ("−1E−3", -1e-3), ("−0", 0.0)]
            {
                assert_eq!(put(text, false, unit), NumberEdit::Set(Some(value)), "{text}");
            }
            assert_eq!(put("−7", true, unit), NumberEdit::Set(Some(-7.0)));
            assert_eq!(put("−7.5", true, unit), NumberEdit::Invalid);
            for bad in ["1e−", "5−3", "−−2", "−", "−inf", "−1,000"] {
                assert_eq!(put(bad, false, unit), NumberEdit::Invalid, "{bad}");
            }
        }
    }

    /// Text typed over a value in one unit (`210 GPa` held as 210000 MPa) is dropped once the
    /// field shows another unit, so the field never shows text that disagrees with what it holds
    /// (#1592); in the same unit the typed text stays.
    #[test]
    fn a_new_unit_drops_the_typed_text() {
        crate::theme::install_look();
        let shown = |unit: &str| {
            let ctx = egui::Context::default();
            let id = Id::unique("modulus");
            ctx.data_mut(|d| d.insert_temp(id, Draft { text: "210 GPa".into(), over: Some(210000.0), unit: Some("MPa".into()) }));
            let shapes = crate::components::test_support::frame(&ctx, 400.0, Vec::new(), |ui| {
                number(ui, id, Some(210000.0), "", false, 160.0, Some(unit));
            });
            crate::components::test_support::flat(&shapes)
                .into_iter()
                .filter_map(|sh| match sh {
                    egui::Shape::Text(t) => Some(t.galley.text().to_string()),
                    _ => None,
                })
                .collect::<Vec<_>>()
        };
        let mpa = shown("MPa");
        assert!(mpa.iter().any(|t| t == "210 GPa"), "{mpa:?}");
        let gpa = shown("GPa");
        assert!(gpa.iter().any(|t| t == "210000") && !gpa.iter().any(|t| t == "210 GPa"), "{gpa:?}");
    }

    #[test]
    fn labels_print_and_parse_as_ranges() {
        assert_eq!(format_labels(&[1, 2, 3, 4, 5, 8, 10, 11]), "1-5, 8, 10, 11");
        assert_eq!(format_labels(&[]), "");
        assert_eq!(format_labels(&[7, 3, 4, 5]), "7, 3-5", "the order is kept");
        assert_eq!(parse_labels("1-5, 8 10,11", 100), Some(vec![1, 2, 3, 4, 5, 8, 10, 11]));
        assert_eq!(parse_labels("", 100), Some(vec![]));
        // A range as long as the numbers go, after others: refused, not expanded.
        assert_eq!(parse_labels("1,2,1-18446744073709551615", 100), None);
        assert_eq!(parse_labels("1,2,3-100", 100).map(|l| l.len()), Some(100));
        assert_eq!(parse_labels("1,2,3-101", 100), None);
        for bad in ["0", "x", "5-3", "1-", "-4", "1-1000"] {
            assert_eq!(parse_labels(bad, 100), None, "{bad}");
        }
        assert_eq!(parse_labels(&format_labels(&[3, 4, 5, 9]), 100), Some(vec![3, 4, 5, 9]));
    }

    #[test]
    fn sides_print_and_parse_as_ranges() {
        let s = [(1, 3), (2, 3), (3, 3), (5, 1), (6, 2), (7, 2)];
        assert_eq!(format_sides(&s), "1-3:3, 5:1, 6:2, 7:2");
        assert_eq!(parse_sides(&format_sides(&s), 100).as_deref(), Some(&s[..]));
        assert_eq!(parse_sides("4:1 9-10:6", 100), Some(vec![(4, 1), (9, 6), (10, 6)]));
        assert_eq!(parse_sides("", 100), Some(vec![]));
        for bad in ["4", "4:", ":3", "0:1", "4:0", "4:256", "1-200:1", "x:1"] {
            assert_eq!(parse_sides(bad, 100), None, "{bad}");
        }
    }

    /// A note under a field is at the kit's caption size, not egui's small text (A3-8).
    #[test]
    fn notes_read_at_caption_size() {
        let ctx = egui::Context::default();
        let s = Style { label_width: 100.0, dim: Color32::GRAY, error: Color32::RED, required: Color32::BLUE };
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| note(ui, &s, "walls by default", s.dim));
        out.textures_delta.clear();
        let sizes: Vec<f32> = out
            .shapes
            .iter()
            .filter_map(|c| if let egui::Shape::Text(t) = &c.shape { t.galley.job.sections.first().map(|x| x.format.font_id.size) } else { None })
            .collect();
        let caption = solidcraft_theme::Tokens::get().font_caption;
        assert!(!sizes.is_empty() && sizes.iter().all(|&x| (x - caption).abs() < 0.01), "{sizes:?} against {caption}");
    }

    #[test]
    fn numbers_print_as_typed() {
        assert_eq!(format_number(210000.0), "210000");
        assert_eq!(format_number(0.3), "0.3");
        assert_eq!(format_number(7.85e-9), "7.85e-9");
        assert_eq!(format_number(-2.0), "-2");
    }
}
