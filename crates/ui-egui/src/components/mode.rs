//! The workspace mode option: a card with a picture of the mode, its name and what it shows.

use egui::{Painter, Rect, Response, Sense, Stroke, Ui, pos2, vec2};
use solidcraft_ui_kit::type_face::semibold;

use crate::theme::Tokens;

/// The thumbnail's height over its width (the design's 200 x 118 thumbnail).
const THUMB_ASPECT: f32 = 118.0 / 200.0;
/// The radio's diameter (the design's mode option radio).
const RADIO: f32 = 14.0;
/// The selected radio's dot radius (the design's mode option radio).
const RADIO_DOT: f32 = 3.5;

/// A mode option card `width` wide: a picture of the mode (`thumb` paints into its rect), a radio
/// with the mode's name, and what it shows; one click target.
pub fn mode_option(ui: &mut Ui, width: f32, name: &str, description: &str, selected: bool, thumb: impl FnOnce(&Painter, Rect)) -> Response {
    let t = Tokens::get(ui.visuals().dark_mode);
    let k = solidcraft_theme::Tokens::get();
    let pad = k.space_10;
    let gap = k.space_8;
    let inner = (width - 2.0 * pad).max(0.0);
    let thumb_h = inner * THUMB_ASPECT;
    let name_colour = if selected { t.accent_ink } else { t.text };
    let name_galley = ui.painter().layout_no_wrap(name.to_owned(), semibold(k.font_label), name_colour);
    let desc_galley = ui.painter().layout(description.to_owned(), egui::FontId::proportional(k.font_small), t.text_dim, inner);
    let head_h = RADIO.max(name_galley.size().y);
    let height = pad + thumb_h + gap + head_h + gap + desc_galley.size().y + pad;
    let (rect, response) = ui.allocate_exact_size(vec2(width, height), Sense::click());
    response.widget_info(|| egui::WidgetInfo::selected(egui::Role::RadioButton, ui.is_enabled(), selected, name));

    let fill = if selected {
        t.accent_soft
    } else if response.hovered() {
        t.hover
    } else {
        t.field
    };
    let border = Stroke::new(1.0, if selected { t.accent } else { t.border });
    let p = ui.painter();
    p.rect(rect, egui::CornerRadius::same(k.radius_lg), fill, border, egui::StrokeKind::Inside);

    let thumb_rect = Rect::from_min_size(rect.min + vec2(pad, pad), vec2(inner, thumb_h));
    p.rect_filled(thumb_rect, egui::CornerRadius::same(k.radius_sm), t.panel_header);
    thumb(&p.with_clip_rect(thumb_rect), thumb_rect);

    let head_top = thumb_rect.bottom() + gap;
    let radio_c = pos2(rect.left() + pad + RADIO / 2.0, head_top + head_h / 2.0);
    p.circle(radio_c, RADIO / 2.0, t.field, border);
    if selected {
        p.circle_filled(radio_c, RADIO_DOT, t.accent);
    }
    let name_pos = pos2(rect.left() + pad + RADIO + k.space_6, head_top + (head_h - name_galley.size().y) / 2.0);
    p.galley(name_pos, name_galley, name_colour);
    p.galley(pos2(rect.left() + pad, head_top + head_h + gap), desc_galley, t.text_dim);
    response
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::test_support::{click, flat, frame, texts};
    use crate::theme::Tokens;
    use egui::{Context, Shape};

    fn draw(selected: bool) -> (Vec<Shape>, Rect) {
        let ctx = Context::default();
        let mut rect = Rect::NOTHING;
        let shapes = frame(&ctx, 400.0, vec![], |ui| {
            rect = mode_option(ui, 220.0, "Study", "Mesh and check", selected, |_, _| {}).rect;
        });
        (shapes, rect)
    }

    /// An option is as wide as asked, tall enough for its picture and text, and names itself.
    #[test]
    fn a_mode_option_fills_its_width_and_shows_its_name() {
        let (shapes, rect) = draw(false);
        assert_eq!(rect.width(), 220.0);
        assert!(rect.height() > 200.0 * 118.0 / 200.0 + 40.0);
        let t = texts(&shapes);
        assert!(t.iter().any(|s| s == "Study"));
        assert!(t.iter().any(|s| s == "Mesh and check"));
    }

    /// The selected option paints the radio dot and an accent-ink name; the other neither.
    #[test]
    fn a_selected_option_is_marked() {
        let t = Tokens::get(egui::Visuals::default().dark_mode);
        let probe = |selected: bool| {
            let (shapes, _) = draw(selected);
            let flat_shapes = flat(&shapes);
            let dot = flat_shapes.iter().any(|s| matches!(s, Shape::Circle(c) if c.fill == t.accent));
            let ink = flat_shapes.iter().any(|s| matches!(s, Shape::Text(x) if x.galley.text() == "Study" && x.galley.job.sections.iter().any(|sec| sec.format.color == t.accent_ink)));
            (dot, ink)
        };
        assert_eq!(probe(true), (true, true));
        assert_eq!(probe(false), (false, false));
    }

    /// A click on an option is reported.
    #[test]
    fn a_mode_option_clicks() {
        let (_, rect) = draw(false);
        let ctx = Context::default();
        frame(&ctx, 400.0, vec![], |ui| {
            mode_option(ui, 220.0, "Study", "Mesh and check", false, |_, _| {});
        });
        let mut clicked = false;
        frame(&ctx, 400.0, click(rect.center()), |ui| {
            clicked = mode_option(ui, 220.0, "Study", "Mesh and check", false, |_, _| {}).clicked();
        });
        assert!(clicked);
    }
}
