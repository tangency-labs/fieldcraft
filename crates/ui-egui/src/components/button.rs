//! Buttons in the design's kinds: the accent action, a quiet secondary one, and an action in a
//! status tone (a warning's or an error's next step).

use egui::{Color32, CornerRadius, CursorIcon, FontId, Response, Role, Sense, Stroke, StrokeKind, Ui, WidgetInfo, vec2};
use solidcraft_ui_kit::type_face::semibold;

use super::Tone;
use crate::theme::Tokens;

/// What a [`button`] is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ButtonKind {
    Primary,
    Secondary,
    Toned(Tone),
}

/// Stroke width of a secondary button's border.
const BORDER: f32 = 1.0;

/// A button labelled `label`; the response reports the click.
pub fn button(ui: &mut Ui, label: &str, kind: ButtonKind) -> Response {
    let t = Tokens::get(ui.visuals().dark_mode);
    let k = solidcraft_theme::Tokens::get();
    let font = match kind {
        ButtonKind::Secondary => FontId::proportional(k.font_small),
        _ => semibold(k.font_small),
    };
    let galley = ui.painter().layout_no_wrap(label.to_owned(), font, Color32::PLACEHOLDER);
    let size = galley.size() + vec2(2.0 * k.space_10, 2.0 * k.space_6);
    let (rect, response) = ui.allocate_exact_size(size, Sense::click());
    let enabled = ui.is_enabled();
    response.widget_info(|| WidgetInfo::labeled(Role::Button, enabled, label));
    let response = response.on_hover_cursor(CursorIcon::PointingHand);
    if ui.is_rect_visible(rect) {
        let hovered = response.hovered();
        let (fill, stroke, ink) = match kind {
            ButtonKind::Primary => (if hovered { t.accent_hover } else { t.accent }, Stroke::NONE, t.on_accent),
            ButtonKind::Secondary => (if hovered { t.hover } else { t.field }, Stroke::new(BORDER, t.border), t.text),
            ButtonKind::Toned(tone) => {
                let base = tone.colour(&t);
                let fill = if hovered { crate::theme::mix(base, Color32::BLACK, crate::theme::ACCENT_HOVER) } else { base };
                (fill, Stroke::NONE, t.ink_on(fill))
            }
        };
        let p = ui.painter();
        p.rect(rect, CornerRadius::same(k.control_radius), fill, stroke, StrokeKind::Inside);
        p.galley(rect.center() - galley.size() / 2.0, galley, ink);
    }
    response
}

#[cfg(test)]
mod tests {
    use egui::{Context, Rect, Shape, Stroke, epaint::TextShape};

    use super::*;
    use crate::components::test_support::{click, flat, frame, rects};
    use crate::theme::Tokens;

    fn text_colour(shapes: &[Shape]) -> Option<egui::Color32> {
        flat(shapes).into_iter().find_map(|s| match s {
            Shape::Text(TextShape { override_text_color, fallback_color, .. }) => Some(override_text_color.unwrap_or(fallback_color)),
            _ => None,
        })
    }

    /// Draws one button over two frames (the second clicks it); its shapes, tokens and whether the click registered.
    fn draw(kind: ButtonKind) -> (Vec<Shape>, Tokens, bool) {
        let ctx = Context::default();
        let mut rect = Rect::NOTHING;
        let mut dark = false;
        let shapes = frame(&ctx, 300.0, vec![], |ui| {
            dark = ui.visuals().dark_mode;
            rect = button(ui, "Apply", kind).rect;
        });
        let mut clicked = false;
        frame(&ctx, 300.0, click(rect.center()), |ui| clicked = button(ui, "Apply", kind).clicked());
        (shapes, Tokens::get(dark), clicked)
    }

    /// Primary is accent-filled with on-accent text, Secondary a bordered field, and a click registers.
    #[test]
    fn buttons_click_and_wear_their_kind() {
        let (shapes, t, clicked) = draw(ButtonKind::Primary);
        assert!(clicked);
        assert!(rects(&shapes).iter().any(|r| r.fill == t.accent));
        assert_eq!(text_colour(&shapes), Some(t.on_accent));

        let (shapes, t, _) = draw(ButtonKind::Secondary);
        assert!(rects(&shapes).iter().any(|r| r.fill == t.field && r.stroke == Stroke::new(1.0, t.border)));
        assert_eq!(text_colour(&shapes), Some(t.text));
    }

    /// A warning-toned button is filled with the warm colour and its ink reads on it.
    #[test]
    fn a_toned_button_reads() {
        let (shapes, t, _) = draw(ButtonKind::Toned(Tone::Warning));
        assert!(rects(&shapes).iter().any(|r| r.fill == t.warm));
        assert_eq!(text_colour(&shapes), Some(t.ink_on(t.warm)));
    }
}
