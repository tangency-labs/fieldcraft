//! Workflow status: the mark a browser row and a stage chip carry, and the stage chip.

use egui::{Painter, Pos2, Response, Sense, Shape, Stroke, Ui, Vec2};
use fieldcraft_engine::progress::Status;
use solidcraft_ui_kit::BackingTooltipExt as _;

use crate::theme::Tokens;

/// The stage chip's side (the design's Stage Chip).
pub const STAGE_CHIP: f32 = 30.0;

/// The status mark's diameter (the design's status mark).
const MARK: f32 = 13.0;
/// The done tick's stroke width (the design's status mark).
const TICK_STROKE: f32 = 1.6;
/// The next ring's stroke width (the design's status mark).
const NEXT_STROKE: f32 = 1.3;
/// The todo and blocked ring's stroke width (the design's status mark).
const RING_STROKE: f32 = 1.0;
/// The exclamation's stroke width (the design's outdated mark).
const BANG_STROKE: f32 = 1.4;
/// The exclamation dot's radius (the design's outdated mark).
const BANG_DOT: f32 = 0.9;
/// The chip's icon side (the design's Stage Chip icon).
const CHIP_ICON: f32 = 20.0;
/// The faded chip's opacity (the design's todo chip).
const TODO_OPACITY: f32 = 0.55;
/// The next chip's border width (the design's next chip).
const NEXT_BORDER: f32 = 2.0;
/// The out-of-date badge centre's offset from the chip's top-left (the design's 13 pt badge at x 19, y −4).
const BADGE_OFFSET: Vec2 = Vec2::new(25.5, 2.5);

/// A stage's status mark centred on `centre`: a tick in a green disc (done), an accent ring (next),
/// a plain ring (todo, blocked), an exclamation in a warm disc (outdated); nothing for optional.
pub fn status_mark(p: &Painter, centre: Pos2, status: Status, t: &Tokens) {
    let r = MARK / 2.0;
    let at = |x: f32, y: f32| centre + Vec2::new(x, y) * r;
    match status {
        Status::Done => {
            p.circle_filled(centre, r, t.ok);
            let _ = p.add(Shape::line(vec![at(-0.45, 0.0), at(-0.1, 0.38), at(0.5, -0.38)], Stroke::new(TICK_STROKE, t.on_accent)));
        }
        Status::Next => {
            p.circle_stroke(centre, r, Stroke::new(NEXT_STROKE, t.accent));
        }
        Status::Todo | Status::Blocked => {
            p.circle_stroke(centre, r, Stroke::new(RING_STROKE, t.border));
        }
        Status::Outdated => {
            p.circle_filled(centre, r, t.warm);
            p.line_segment([at(0.0, -0.5), at(0.0, 0.1)], Stroke::new(BANG_STROKE, t.text));
            p.circle_filled(at(0.0, 0.48), BANG_DOT, t.text);
        }
        Status::Optional => {}
    }
}

/// A stage's chip: its icon in a square that clicks, bordered by its status: done in full colour,
/// next outlined in the accent, todo, blocked and optional faded; a stage out of date carries a
/// warning badge.
pub fn stage_chip(ui: &mut Ui, icon: &str, status: Status, tip: &str) -> Response {
    let (rect, response) = ui.allocate_exact_size(Vec2::splat(STAGE_CHIP), Sense::click());
    response.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, ui.is_enabled(), tip));
    let t = Tokens::get(ui.visuals().dark_mode);
    let k = solidcraft_theme::Tokens::get();
    let faded = matches!(status, Status::Todo | Status::Blocked | Status::Optional);
    let fade = |c: egui::Color32| if faded { c.gamma_multiply(TODO_OPACITY) } else { c };
    let fill = if response.hovered() { t.hover } else { t.field };
    let border = if status == Status::Next { Stroke::new(NEXT_BORDER, t.accent) } else { Stroke::new(1.0, fade(t.border)) };
    let radius = egui::CornerRadius::same(k.control_radius);
    let p = ui.painter();
    p.rect(rect, radius, fade(fill), border, egui::StrokeKind::Inside);
    let icon_rect = egui::Rect::from_center_size(rect.center(), Vec2::splat(CHIP_ICON));
    if faded {
        crate::icons::paint_faded(ui, icon, icon_rect, crate::icons::Look::Normal, TODO_OPACITY);
    } else {
        crate::icons::paint(ui, icon, icon_rect, crate::icons::Look::Normal);
    }
    // Done is shown by the chip in full colour; only a stage out of date carries a badge.
    if status == Status::Outdated {
        status_mark(ui.painter(), rect.min + BADGE_OFFSET, status, &t);
    }
    response.backing_on_hover_text(tip)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::test_support::{click, flat, frame};
    use egui::Context;

    fn mark_shapes(status: Status) -> Vec<Shape> {
        let ctx = Context::default();
        let t = Tokens::get(false);
        let shapes = frame(&ctx, 200.0, vec![], |ui| {
            let p = ui.painter().clone();
            status_mark(&p, Pos2::new(50.0, 50.0), status, &t);
        });
        flat(&shapes)
    }

    fn chip_fill(status: Status) -> egui::Color32 {
        let ctx = Context::default();
        let shapes = frame(&ctx, 200.0, vec![], |ui| {
            stage_chip(ui, "mesh.hex.generate", status, "Mesh");
        });
        flat(&shapes).into_iter().find_map(|s| if let Shape::Rect(r) = s { Some(r.fill) } else { None }).unwrap_or(egui::Color32::TRANSPARENT)
    }

    /// A stage chip is the design's 30 pt square and reports a click.
    #[test]
    fn a_stage_chip_is_the_design_size_and_clicks() {
        let ctx = Context::default();
        let mut rect = egui::Rect::NOTHING;
        frame(&ctx, 200.0, vec![], |ui| {
            rect = stage_chip(ui, "mesh.hex.generate", Status::Next, "Mesh").rect;
        });
        assert_eq!(rect.size(), Vec2::splat(STAGE_CHIP));
        let mut clicked = false;
        frame(&ctx, 200.0, click(rect.center()), |ui| {
            clicked = stage_chip(ui, "mesh.hex.generate", Status::Next, "Mesh").clicked();
        });
        assert!(clicked);
    }

    /// Each status paints its own colours: done a filled ok circle, next an accent ring, optional nothing.
    #[test]
    fn status_marks_paint_in_their_status_colours() {
        let t = Tokens::get(false);
        let done = mark_shapes(Status::Done);
        assert!(done.iter().any(|s| matches!(s, Shape::Circle(c) if c.fill == t.ok)));
        let next = mark_shapes(Status::Next);
        assert!(next.iter().any(|s| matches!(s, Shape::Circle(c) if c.stroke.color == t.accent && c.fill == egui::Color32::TRANSPARENT)));
        assert!(mark_shapes(Status::Optional).is_empty());
    }

    /// A done chip carries no badge (no disc in the ok colour); an out-of-date one carries the warning badge.
    #[test]
    fn only_an_outdated_chip_has_a_badge() {
        let discs = |status: Status, colour: fn(&Tokens) -> egui::Color32| {
            let ctx = Context::default();
            let t = Tokens::get(ctx.global_style().visuals.dark_mode);
            let colour = colour(&t);
            let shapes = frame(&ctx, 200.0, vec![], |ui| {
                stage_chip(ui, "mesh.hex.generate", status, "Mesh");
            });
            flat(&shapes).iter().filter(|s| matches!(s, Shape::Circle(c) if c.fill == colour)).count()
        };
        assert_eq!(discs(Status::Done, |t| t.ok), 0);
        assert_eq!(discs(Status::Outdated, |t| t.warm), 1);
    }

    /// A todo chip is drawn faded against a next chip.
    #[test]
    fn a_todo_chip_is_faded() {
        assert!(chip_fill(Status::Todo).a() < chip_fill(Status::Next).a());
    }
}
