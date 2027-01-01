//! The key of the colour-by-section view ([`fieldcraft_engine::section_colors`]): one row per
//! section (its colour, name and what it is) and the elements without a section in the warning
//! colour, bottom left over the viewport.

use std::hash::{Hash, Hasher};
use std::sync::Arc;

use egui::{Align2, Color32, FontId, Rect, pos2, vec2};
use fieldcraft_engine::section_colors::{ColorBy, SectionColors};

use crate::ModelApp;
use crate::theme::Tokens;

const PAD: f32 = 10.0;
const SWATCH: f32 = 12.0;
const LINE: f32 = 20.0;
/// Rows shown at most before "… n more" (fewer where the viewport is short).
const MAX_ROWS: usize = 12;

/// Whether the viewport paints the model by section: asked for, and the model's element faces
/// drawn (no results plot, live preview or imported result in their place, the mesh shown and
/// not as wireframe).
pub fn paints(app: &ModelApp) -> bool {
    app.session.color_by == ColorBy::Section
        && app.plot.1.is_none()
        && app.ui.show().mesh
        && app.ui.style != crate::scene::Style::Wireframe
        && !app.session.model.elements().is_empty()
        && app.external_drawn().is_none()
        && !crate::monitor::preview_active(app)
}

/// The colours the viewport paints by, when it [`paints`] by section: made once per model,
/// theme and unit change, and shared by the scene, the key's place and the key.
pub fn colors(app: &ModelApp, t: &Tokens) -> Option<Arc<SectionColors>> {
    if !paints(app) {
        return None;
    }
    let mut h = std::hash::DefaultHasher::new();
    (app.session.revision(), app.ui.dark, crate::theme::revision(), app.session.units().label()).hash(&mut h);
    let key = h.finish();
    let mut slot = app.section_colors.lock().ok()?;
    if slot.0 != Some(key) || slot.1.is_none() {
        *slot = (Some(key), Some(Arc::new(fieldcraft_engine::section_colors::section_colors(&app.session, &t.palette()))));
    }
    slot.1.clone()
}

fn color(c: fieldcraft_render::Rgb) -> Color32 {
    Color32::from_rgb(c.0, c.1, c.2)
}

/// The key's lines, as many section rows as `room` lines allow (the "No section" line always
/// kept): (colour, text, count).
fn lines(c: &SectionColors, room: usize) -> Vec<(Color32, String, String)> {
    let reserved = usize::from(c.missing > 0);
    let fits = room.saturating_sub(reserved).max(1);
    let shown = if c.rows.len() <= fits.min(MAX_ROWS) { c.rows.len() } else { fits.min(MAX_ROWS).saturating_sub(1) };
    let mut out: Vec<(Color32, String, String)> =
        c.rows.iter().take(shown).map(|r| (color(r.color), format!("{} · {}", r.name, r.what), fieldcraft_engine::thousands(r.elements))).collect();
    if c.rows.len() > shown {
        out.push((Color32::TRANSPARENT, format!("… {} more", c.rows.len() - shown), String::new()));
    }
    if c.missing > 0 {
        out.push((color(c.missing_color), "No section".into(), fieldcraft_engine::thousands(c.missing)));
    }
    out
}

/// Where the key goes in `content` (bottom left), as `painter` lays its text out.
pub fn rect(app: &ModelApp, painter: &egui::Painter, content: Rect, t: &Tokens) -> Option<Rect> {
    let c = colors(app, t)?;
    Some(layout(&c, painter, content))
}

/// The lines the key has room for in `content`: its height less the padding and the heading.
fn room(content: Rect) -> usize {
    ((content.height() - PAD * 4.0) / LINE - 1.0).floor().max(0.0) as usize
}

fn layout(c: &SectionColors, painter: &egui::Painter, content: Rect) -> Rect {
    let k = solidcraft_theme::Tokens::get();
    let font = FontId::proportional(k.font_body);
    let rows = lines(c, room(content));
    let widest = rows
        .iter()
        .map(|(_, text, n)| {
            painter.layout_no_wrap(text.clone(), font.clone(), Color32::WHITE).size().x
                + painter.layout_no_wrap(n.clone(), font.clone(), Color32::WHITE).size().x
        })
        .fold(painter.layout_no_wrap("Sections".into(), FontId::proportional(k.font_heading), Color32::WHITE).size().x, f32::max);
    // No wider than the content: a long section name is cut short when drawn ([`label_room`]).
    let width = (PAD * 3.0 + SWATCH + widest + PAD).min((content.width() - 2.0 * PAD).max(PAD * 4.0 + SWATCH));
    let size = vec2(width, PAD * 2.0 + LINE * (rows.len() as f32 + 1.0));
    Rect::from_min_size(pos2(content.left() + PAD, (content.bottom() - PAD - size.y).max(content.top())), size)
}

/// Draw the key over `content`.
/// The room a row's label has in `frame`: what is left beside its swatch and its count.
fn label_room(frame: Rect, count: f32) -> f32 {
    (frame.width() - PAD * 3.0 - SWATCH - PAD - count).max(0.0)
}

pub fn show(app: &ModelApp, painter: &egui::Painter, content: Rect, t: &Tokens) {
    let Some(c) = colors(app, t) else { return };
    let k = solidcraft_theme::Tokens::get();
    let frame = layout(&c, painter, content);
    painter.rect_filled(frame, k.radius_sm, t.overlay);
    let font = FontId::proportional(k.font_body);
    painter.text(frame.left_top() + vec2(PAD, PAD), Align2::LEFT_TOP, "Sections", FontId::proportional(k.font_heading), t.overlay_text);
    for (i, (swatch, text, n)) in lines(&c, room(content)).into_iter().enumerate() {
        let y = frame.top() + PAD + LINE * (i as f32 + 1.0) + LINE * 0.5;
        let x = frame.left() + PAD;
        if swatch != Color32::TRANSPARENT {
            painter.rect_filled(Rect::from_center_size(pos2(x + SWATCH * 0.5, y), vec2(SWATCH, SWATCH)), 2.0, swatch);
        }
        let missing = text == "No section";
        let count = painter.text(pos2(frame.right() - PAD, y), Align2::RIGHT_CENTER, n, font.clone(), t.text_dim);
        // The label on one line, cut short with an ellipsis where the key is narrower than it.
        let mut job = egui::text::LayoutJob::simple_singleline(text, font.clone(), if missing { t.error } else { t.overlay_text });
        job.wrap = egui::text::TextWrapping {
            max_width: label_room(frame, count.width()),
            max_rows: 1,
            break_anywhere: true,
            overflow_character: Some('…'),
        };
        let galley = painter.layout_job(job);
        painter.galley(pos2(x + SWATCH + PAD, y - galley.size().y / 2.0), galley, t.overlay_text);
    }
}
