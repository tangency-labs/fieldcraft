//! FieldCraft's design-system components: the reusable widgets the workspace screens are built
//! from, one per component of the design file's Components board, in [`crate::theme::Tokens`]
//! colours and the kit's type and spacing.
//!
//! What the kit already draws stays the kit's: the ribbon button and the tab (the kit's ribbon
//! and tab row, `crate::toolbar`), the browser row (the kit's tree rows, `crate::browser`, with
//! [`status_mark`]), the toggle (`solidcraft_ui_kit::switch_at`), the plain buttons
//! (`solidcraft_ui_kit::button`, `primary_button`) and the user's message bubble
//! (`solidcraft_ui_kit::assistant_bubble`). The rest are FieldCraft's: [`button`] in a status
//! tone, [`status_mark`], [`stage_chip`], [`feed_event`], [`command_row`],
//! [`check_row`] and [`mode_option`].
//!
//! Components draw and report clicks; what a click does, and where the caller records the
//! component's rect for `ui.inspect`, stay with the caller.

mod button;
mod feed;
mod mode;
mod stage;

pub use button::{ButtonKind, button};
pub use feed::{FeedAction, FeedEvent, check_row, command_row, feed_event};
pub use mode::mode_option;
pub use stage::{STAGE_CHIP, stage_chip, status_mark};

use egui::Color32;

use crate::theme::Tokens;

/// A status a component shows: the Study feed's done, outdated and blocked events and their checks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tone {
    Ok,
    Warning,
    Error,
}

impl Tone {
    /// Its colour: borders, marks and toned buttons.
    pub fn colour(self, t: &Tokens) -> Color32 {
        match self {
            Tone::Ok => t.ok,
            Tone::Warning => t.warm,
            Tone::Error => t.error,
        }
    }

    /// Its wash: behind badges and check rows.
    pub fn wash(self, t: &Tokens) -> Color32 {
        match self {
            Tone::Ok => t.ok_soft,
            Tone::Warning => t.warm_soft,
            Tone::Error => t.error_soft,
        }
    }
}

/// Drawing components in a bare egui frame, for their tests.
#[cfg(test)]
pub(crate) mod test_support {
    use egui::{Context, Event, PointerButton, Pos2, RawInput, Rect, Shape, Ui, epaint::RectShape, vec2};

    /// One frame `width` × 800 points wide with `events`, `draw` inside it; the shapes it painted.
    pub fn frame(ctx: &Context, width: f32, events: Vec<Event>, draw: impl FnOnce(&mut Ui)) -> Vec<Shape> {
        let raw = RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(width, 800.0))), events, ..Default::default() };
        let mut draw = Some(draw);
        let mut out = ctx.run_ui(raw, |ui| {
            if let Some(draw) = draw.take() {
                draw(ui);
            }
        });
        out.textures_delta.clear();
        out.shapes.into_iter().map(|c| c.shape).collect()
    }

    /// A primary click at `at`: move, press, release.
    pub fn click(at: Pos2) -> Vec<Event> {
        let modifiers = egui::Modifiers::default();
        vec![
            Event::PointerMoved(at),
            Event::PointerButton { pos: at, button: PointerButton::Primary, pressed: true, modifiers },
            Event::PointerButton { pos: at, button: PointerButton::Primary, pressed: false, modifiers },
        ]
    }

    /// The shapes with every nested `Shape::Vec` opened, in paint order.
    pub fn flat(shapes: &[Shape]) -> Vec<Shape> {
        let mut out = Vec::new();
        open(shapes, &mut out);
        out
    }

    fn open(shapes: &[Shape], out: &mut Vec<Shape>) {
        for s in shapes {
            match s {
                Shape::Vec(v) => open(v, out),
                other => out.push(other.clone()),
            }
        }
    }

    /// Every rectangle the shapes paint, in order.
    pub fn rects(shapes: &[Shape]) -> Vec<RectShape> {
        flat(shapes).into_iter().filter_map(|s| if let Shape::Rect(r) = s { Some(r) } else { None }).collect()
    }

    /// Every text the shapes draw, in order.
    pub fn texts(shapes: &[Shape]) -> Vec<String> {
        flat(shapes).into_iter().filter_map(|s| if let Shape::Text(t) = s { Some(t.galley.text().to_string()) } else { None }).collect()
    }
}
