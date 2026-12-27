//! The Study feed's parts: events, messages, command rows and check rows.

use egui::text::{LayoutJob, TextWrapping};
use egui::{
    Align, Color32, CornerRadius, FontId, Frame, Layout, Margin, Painter, Pos2, Response, RichText, Sense, Shape, Stroke, Ui, Vec2, pos2, vec2,
};
use solidcraft_ui_kit::type_face::semibold;

use super::{ButtonKind, Tone, button};
use crate::theme::Tokens;

/// An action button under a feed event.
#[derive(Clone, Copy, Debug)]
pub struct FeedAction<'a> {
    pub label: &'a str,
    pub tooltip: Option<&'a str>,
    /// The event's main action (filled), else a secondary one.
    pub primary: bool,
}

/// A feed event: what happened, when, and what to do next.
#[derive(Clone, Copy, Debug)]
pub struct FeedEvent<'a> {
    pub tone: Tone,
    pub title: &'a str,
    pub time: &'a str,
    pub detail: &'a str,
    pub actions: &'a [FeedAction<'a>],
}

/// The head badge's diameter.
const BADGE: f32 = 20.0;
/// The badge glyph's unit: its drawing is laid out in twentieths of the badge.
const GLYPH_UNIT: f32 = BADGE / 20.0;
/// The badge glyph's stroke width.
const GLYPH_STROKE: f32 = 1.75;
/// Radius of the circular arrow, in glyph units.
const ARROW_RADIUS: f32 = 5.0;
/// Segments of the circular arrow's arc (about 300 degrees).
const ARROW_STEPS: usize = 20;
/// Start angle of the circular arrow's arc.
const ARROW_START: f32 = -1.0;
/// Sweep of the circular arrow's arc (300 degrees).
const ARROW_SWEEP: f32 = 300.0 * std::f32::consts::PI / 180.0;
/// A feed card's border width.
const CARD_BORDER: f32 = 1.0;
/// A command row's mark size.
const MARK: f32 = 10.0;
/// Stroke width of a command row's mark.
const MARK_STROKE: f32 = 1.5;
/// A check row's dot radius.
const CHECK_DOT: f32 = 3.0;
/// Extra vertical margin of a check row.
const CHECK_PAD: f32 = 1.0;

fn tick(p: &Painter, c: Pos2, half: f32, colour: Color32, width: f32) {
    let pts = vec![c + vec2(-0.8, 0.05) * half, c + vec2(-0.2, 0.6) * half, c + vec2(0.8, -0.6) * half];
    p.add(Shape::line(pts, Stroke::new(width, colour)));
}

fn arrow(p: &Painter, c: Pos2, colour: Color32) {
    let s = Stroke::new(GLYPH_STROKE, colour);
    let r = ARROW_RADIUS * GLYPH_UNIT;
    let at = |a: f32| c + vec2(a.cos(), a.sin()) * r;
    let pts: Vec<Pos2> = (0..=ARROW_STEPS).map(|i| at(ARROW_START + ARROW_SWEEP * i as f32 / ARROW_STEPS as f32)).collect();
    p.add(Shape::line(pts, s));
    let end = ARROW_START + ARROW_SWEEP;
    let tip = at(end);
    let tangent = vec2(-end.sin(), end.cos());
    let normal = vec2(end.cos(), end.sin());
    let back = tangent * (-3.0 * GLYPH_UNIT);
    let wing = normal * (2.0 * GLYPH_UNIT);
    p.add(Shape::line(vec![tip + back + wing, tip, tip + back - wing], s));
}

fn bang(p: &Painter, c: Pos2, colour: Color32) {
    let u = GLYPH_UNIT;
    p.add(Shape::line_segment([c + vec2(0.0, -5.0 * u), c + vec2(0.0, 1.5 * u)], Stroke::new(GLYPH_STROKE, colour)));
    p.circle_filled(c + vec2(0.0, 4.5 * u), u, colour);
}

fn badge(ui: &mut Ui, tone: Tone, t: &Tokens) {
    let (rect, _) = ui.allocate_exact_size(Vec2::splat(BADGE), Sense::hover());
    let p = ui.painter();
    p.circle_filled(rect.center(), BADGE / 2.0, tone.wash(t));
    match tone {
        Tone::Ok => tick(p, rect.center(), 5.0 * GLYPH_UNIT, t.ok, GLYPH_STROKE),
        Tone::Warning => arrow(p, rect.center(), t.text),
        Tone::Error => bang(p, rect.center(), t.error),
    }
}

/// A feed event card; the index of the action clicked.
pub fn feed_event(ui: &mut Ui, event: &FeedEvent<'_>) -> Option<usize> {
    let t = Tokens::get(ui.visuals().dark_mode);
    let k = solidcraft_theme::Tokens::get();
    let inner = (ui.available_width() - 2.0 * (k.space_10 + CARD_BORDER)).max(0.0);
    let mut clicked = None;
    Frame::NONE
        .fill(t.field)
        .stroke(Stroke::new(CARD_BORDER, event.tone.colour(&t)))
        .corner_radius(CornerRadius::same(k.radius_lg))
        .inner_margin(Margin::same(k.space_10 as i8))
        .show(ui, |ui| {
            ui.set_width(inner);
            ui.spacing_mut().item_spacing.y = k.space_8;
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = k.space_8;
                badge(ui, event.tone, &t);
                ui.label(RichText::new(event.title).font(semibold(k.font_label)).color(t.text));
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    ui.label(RichText::new(event.time).font(FontId::proportional(k.font_panel)).color(t.text_dim));
                });
            });
            ui.label(RichText::new(event.detail).font(FontId::proportional(k.font_small)).color(t.text_dim));
            if !event.actions.is_empty() {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = k.space_6;
                    for (i, a) in event.actions.iter().enumerate() {
                        let kind = match (a.primary, event.tone) {
                            (false, _) => ButtonKind::Secondary,
                            (true, Tone::Ok) => ButtonKind::Primary,
                            (true, tone) => ButtonKind::Toned(tone),
                        };
                        let response = button(ui, a.label, kind);
                        if response.clicked() {
                            clicked = Some(i);
                        }
                        if let Some(tip) = a.tooltip {
                            response.on_hover_text(tip);
                        }
                    }
                });
            }
        });
    clicked
}

fn cross(p: &Painter, c: Pos2, colour: Color32) {
    let h = MARK / 2.0 - 1.0;
    let s = Stroke::new(MARK_STROKE, colour);
    p.line_segment([c + vec2(-h, -h), c + vec2(h, h)], s);
    p.line_segment([c + vec2(-h, h), c + vec2(h, -h)], s);
}

/// A command that ran, in its tone (a tick, a warning dot or a cross), named in words (its label,
/// never its id), and what it gave.
pub fn command_row(ui: &mut Ui, tone: Tone, name: &str, result: &str) -> Response {
    let t = Tokens::get(ui.visuals().dark_mode);
    let k = solidcraft_theme::Tokens::get();
    let width = ui.available_width();
    let res = ui.painter().layout_no_wrap(result.to_owned(), FontId::proportional(k.font_panel), Color32::PLACEHOLDER);
    let cmd_x = k.space_8 + MARK + k.space_6;
    let room = (width - cmd_x - k.space_6 - res.size().x - k.space_8).max(0.0);
    let mut job = LayoutJob::simple_singleline(name.to_owned(), FontId::proportional(k.font_small), Color32::PLACEHOLDER);
    job.wrap = TextWrapping::truncate_at_width(room);
    let cmd = ui.painter().layout_job(job);
    let height = cmd.size().y.max(res.size().y).max(MARK) + 2.0 * k.space_2;
    let (rect, response) = ui.allocate_exact_size(vec2(width, height), Sense::click());
    if ui.is_rect_visible(rect) {
        let p = ui.painter();
        if response.hovered() {
            p.rect_filled(rect, CornerRadius::same(k.control_radius), t.hover);
        }
        let mark = pos2(rect.left() + k.space_8 + MARK / 2.0, rect.center().y);
        match tone {
            Tone::Ok => tick(p, mark, MARK / 2.0, t.ok, MARK_STROKE),
            Tone::Warning => {
                p.circle_filled(mark, CHECK_DOT, tone.colour(&t));
            }
            Tone::Error => cross(p, mark, t.error),
        }
        p.galley(pos2(rect.left() + cmd_x, rect.center().y - cmd.size().y / 2.0), cmd, t.text);
        p.galley(pos2(rect.right() - k.space_8 - res.size().x, rect.center().y - res.size().y / 2.0), res, t.text_dim);
    }
    response
}

/// A check in a status tone: its label and value.
pub fn check_row(ui: &mut Ui, tone: Tone, label: &str, value: &str) -> Response {
    let t = Tokens::get(ui.visuals().dark_mode);
    let k = solidcraft_theme::Tokens::get();
    let font = FontId::proportional(k.font_small);
    let width = ui.available_width();
    let name = ui.painter().layout_no_wrap(label.to_owned(), font.clone(), Color32::PLACEHOLDER);
    let val = ui.painter().layout_no_wrap(value.to_owned(), font, Color32::PLACEHOLDER);
    let pad = k.space_4 + CHECK_PAD;
    let (rect, response) = ui.allocate_exact_size(vec2(width, name.size().y.max(val.size().y) + 2.0 * pad), Sense::hover());
    if ui.is_rect_visible(rect) {
        let p = ui.painter();
        p.rect_filled(rect, CornerRadius::same(k.control_radius), tone.wash(&t));
        p.circle_filled(pos2(rect.left() + k.space_8 + CHECK_DOT, rect.center().y), CHECK_DOT, tone.colour(&t));
        let x = rect.left() + k.space_8 + 2.0 * CHECK_DOT + k.space_6;
        p.galley(pos2(x, rect.center().y - name.size().y / 2.0), name, t.text);
        p.galley(pos2(rect.right() - k.space_8 - val.size().x, rect.center().y - val.size().y / 2.0), val, t.text_dim);
    }
    response
}

#[cfg(test)]
mod tests {
    use egui::{Context, Pos2, Rect, Shape, Stroke, epaint::TextShape};

    use super::*;
    use crate::components::test_support::{click, flat, frame, rects, texts};
    use crate::theme::Tokens;

    /// The centre of the first text `what` draws.
    fn text_at(shapes: &[Shape], what: &str) -> Option<(Pos2, Rect)> {
        flat(shapes).into_iter().find_map(|s| match s {
            Shape::Text(TextShape { pos, galley, .. }) if galley.text() == what => Some((pos, Rect::from_min_size(pos, galley.size()))),
            _ => None,
        })
    }

    fn tokens(ctx: &Context) -> Tokens {
        Tokens::get(ctx.global_style().visuals.dark_mode)
    }

    const ACTIONS: [FeedAction<'static>; 2] =
        [FeedAction { tooltip: None, label: "Keep as is", primary: false }, FeedAction { tooltip: None, label: "Review 2 items", primary: true }];

    fn event(tone: Tone) -> FeedEvent<'static> {
        FeedEvent { tone, title: "Mesh outdated", time: "2 min", detail: "The geometry changed.", actions: &ACTIONS }
    }

    /// Clicking the primary action of a warning event reports its index.
    #[test]
    fn a_feed_event_reports_the_clicked_action() {
        let ctx = Context::default();
        let shapes = frame(&ctx, 300.0, vec![], |ui| {
            feed_event(ui, &event(Tone::Warning));
        });
        let (_, rect) = text_at(&shapes, "Review 2 items").expect("action text drawn");
        let mut got = None;
        frame(&ctx, 300.0, click(rect.center()), |ui| got = feed_event(ui, &event(Tone::Warning)));
        assert_eq!(got, Some(1));
    }

    /// The card shows title, time and detail, and an Ok event is bordered in the ok colour.
    #[test]
    fn a_feed_event_shows_title_time_and_detail() {
        let ctx = Context::default();
        let shapes = frame(&ctx, 300.0, vec![], |ui| {
            feed_event(ui, &event(Tone::Ok));
        });
        let all = texts(&shapes);
        for want in ["Mesh outdated", "2 min", "The geometry changed."] {
            assert!(all.iter().any(|s| s == want), "{want} in {all:?}");
        }
        let t = tokens(&ctx);
        assert!(rects(&shapes).iter().any(|r| r.stroke == Stroke::new(1.0, t.ok)));
    }

    /// A command row and a check row show their texts; an Ok check is washed in ok_soft.
    #[test]
    fn command_and_check_rows_show_their_values() {
        let ctx = Context::default();
        let shapes = frame(&ctx, 300.0, vec![], |ui| {
            command_row(ui, Tone::Ok, "Quality", "160 valid");
            check_row(ui, Tone::Ok, "Energy balance", "0.06 %");
        });
        let all = texts(&shapes);
        for want in ["Quality", "160 valid", "Energy balance", "0.06 %"] {
            assert!(all.iter().any(|s| s == want), "{want} in {all:?}");
        }
        let t = tokens(&ctx);
        assert!(rects(&shapes).iter().any(|r| r.fill == t.ok_soft));
    }
}
