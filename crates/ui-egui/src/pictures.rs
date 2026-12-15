//! Pictures in a field's help ([`fieldcraft_engine::schema::Field::picture`]): small diagrams of
//! what a setting does, drawn here in the theme's colours, so they follow light and dark and stay
//! sharp at any scale. They hold no words (the help under them does) and no file: there is no
//! asset to keep or attribute.
//!
//! Each is drawn on an artboard of [`WIDTH`] × [`HEIGHT`] units, mapped onto the room it is given:
//! the part in the theme's soft accent, the grid's cells in its dim text colour, the triangles of
//! a surface in its accent, what the setting changes in its warm colour, and a stress peak in its
//! error red.

use egui::{Color32, Painter, Pos2, Rect, Shape, Stroke, Ui, pos2, vec2};

/// The artboard, in units.
const WIDTH: f32 = 240.0;
const HEIGHT: f32 = 132.0;

/// The widest a picture is drawn in a help, in points.
const MOST_WIDTH: f32 = 300.0;

/// The side of a cell of the pictures that show the whole part, and of the close-up's.
const CELL: f32 = 20.0;
const CLOSE_CELL: f32 = 40.0;

/// The colours of a picture.
struct Ink {
    /// Behind the picture, and in a hole of the part.
    ground: Color32,
    part: Color32,
    outline: Color32,
    grid: Color32,
    accent: Color32,
    warm: Color32,
    peak: Color32,
}

impl Ink {
    fn of(ui: &Ui) -> Ink {
        let t = crate::theme::Tokens::get(ui.visuals().dark_mode);
        Ink {
            ground: solidcraft_theme::Tokens::get().dialog_body.to_opaque(),
            part: t.accent_soft,
            outline: t.text,
            grid: t.text_dim.gamma_multiply(0.55),
            accent: t.accent,
            warm: t.warm,
            peak: t.error,
        }
    }
}

/// Artboard units to the screen.
struct Board {
    painter: Painter,
    origin: Pos2,
    scale: f32,
}

impl Board {
    fn p(&self, (x, y): (f32, f32)) -> Pos2 {
        pos2(self.origin.x + x * self.scale, self.origin.y + y * self.scale)
    }

    /// A line `width` units wide, never thinner than half a point.
    fn stroke(&self, width: f32, color: Color32) -> Stroke {
        Stroke::new((width * self.scale).max(0.5), color)
    }

    fn fill(&self, min: (f32, f32), max: (f32, f32), color: Color32) {
        self.painter.rect_filled(Rect::from_two_pos(self.p(min), self.p(max)), 0.0, color);
    }

    fn disc(&self, centre: (f32, f32), radius: f32, color: Color32) {
        self.painter.circle_filled(self.p(centre), radius * self.scale, color);
    }

    fn ring(&self, centre: (f32, f32), radius: f32, width: f32, color: Color32) {
        self.painter.circle_stroke(self.p(centre), radius * self.scale, self.stroke(width, color));
    }

    fn line(&self, a: (f32, f32), b: (f32, f32), width: f32, color: Color32) {
        self.painter.line_segment([self.p(a), self.p(b)], self.stroke(width, color));
    }

    fn open(&self, points: &[(f32, f32)], width: f32, color: Color32) {
        self.painter.add(Shape::line(points.iter().map(|p| self.p(*p)).collect(), self.stroke(width, color)));
    }

    fn closed(&self, points: &[(f32, f32)], width: f32, color: Color32) {
        self.painter.add(Shape::closed_line(points.iter().map(|p| self.p(*p)).collect(), self.stroke(width, color)));
    }

    fn convex(&self, points: &[(f32, f32)], color: Color32) {
        self.painter.add(Shape::convex_polygon(points.iter().map(|p| self.p(*p)).collect(), color, Stroke::NONE));
    }

    /// The lines of `columns` × `rows` cells of side `cell` from `min`.
    fn grid(&self, min: (f32, f32), columns: usize, rows: usize, cell: f32, color: Color32) {
        let (width, height) = (columns as f32 * cell, rows as f32 * cell);
        for i in 0..=columns {
            let x = min.0 + i as f32 * cell;
            self.line((x, min.1), (x, min.1 + height), 0.7, color);
        }
        for j in 0..=rows {
            let y = min.1 + j as f32 * cell;
            self.line((min.0, y), (min.0 + width, y), 0.7, color);
        }
    }

    /// The cell at `min` of side `side` halved along both axes, and `levels - 1` times more the
    /// quarter that holds `toward` (each one it lies on the edge of).
    fn divide(&self, min: (f32, f32), side: f32, levels: usize, toward: (f32, f32), color: Color32) {
        if levels == 0 {
            return;
        }
        let half = side / 2.0;
        self.line((min.0 + half, min.1), (min.0 + half, min.1 + side), 1.1, color);
        self.line((min.0, min.1 + half), (min.0 + side, min.1 + half), 1.1, color);
        for quarter in [min, (min.0 + half, min.1), (min.0, min.1 + half), (min.0 + half, min.1 + half)] {
            let holds = |at: f32, low: f32| at >= low - 0.01 && at <= low + half + 0.01;
            if holds(toward.0, quarter.0) && holds(toward.1, quarter.1) {
                self.divide(quarter, half, levels - 1, toward, color);
            }
        }
    }

    /// A dimension from `a` to `b`: a line with a tick across each end.
    fn dimension(&self, a: (f32, f32), b: (f32, f32), color: Color32) {
        self.line(a, b, 1.2, color);
        // Across the line; no tick for a dimension of no length (`normalized` of zero is zero).
        let tick = vec2(a.1 - b.1, b.0 - a.0).normalized() * 4.0;
        for end in [a, b] {
            self.line((end.0 - tick.x, end.1 - tick.y), (end.0 + tick.x, end.1 + tick.y), 1.2, color);
        }
    }

    /// A stress peak: discs that fade outward.
    fn peak(&self, centre: (f32, f32), color: Color32) {
        for (radius, strength) in [(16.0, 0.18), (10.0, 0.32), (5.0, 0.6)] {
            self.disc(centre, radius, color.gamma_multiply(strength));
        }
    }
}

/// `n` + 1 points of the circle about `centre` from angle `from` to angle `to`, in radians.
fn arc(centre: (f32, f32), radius: f32, from: f32, to: f32, n: usize) -> Vec<(f32, f32)> {
    (0..=n).map(|i| from + (to - from) * i as f32 / n.max(1) as f32).map(|a| (centre.0 + radius * a.cos(), centre.1 + radius * a.sin())).collect()
}

/// Cell size: an L-shaped part in the grid's cells, the side of one of them marked.
fn cell_size(b: &Board, ink: &Ink) {
    b.fill((30.0, 74.0), (210.0, 104.0), ink.part);
    b.fill((30.0, 18.0), (110.0, 74.0), ink.part);
    b.grid((20.0, 10.0), 10, 5, CELL, ink.grid);
    b.closed(&[(30.0, 18.0), (110.0, 18.0), (110.0, 74.0), (210.0, 74.0), (210.0, 104.0), (30.0, 104.0)], 1.6, ink.outline);
    // A cell of the lowest row, which the part's underside cuts.
    b.fill((140.0, 90.0), (160.0, 110.0), ink.warm.gamma_multiply(0.35));
    b.closed(&[(140.0, 90.0), (160.0, 90.0), (160.0, 110.0), (140.0, 110.0)], 1.8, ink.warm);
    b.dimension((140.0, 122.0), (160.0, 122.0), ink.warm);
}

/// Adaptive rounds: a close-up of an inside corner, where the stress peaks. Round by round the
/// cells of material at it are divided again.
fn adapt(b: &Board, ink: &Ink) {
    let corner = (120.0, 80.0);
    // The upright is left of the corner, the foot below it.
    b.fill((0.0, 0.0), (corner.0, HEIGHT), ink.part);
    b.fill(corner, (WIDTH, HEIGHT), ink.part);
    b.grid((0.0, 0.0), 6, 4, CLOSE_CELL, ink.grid);
    b.peak(corner, ink.peak);
    for cell in [(80.0, 40.0), (80.0, 80.0), (120.0, 80.0)] {
        b.divide(cell, CLOSE_CELL, 3, corner, ink.warm);
    }
    b.open(&[(corner.0, 0.0), corner, (WIDTH, corner.1)], 1.8, ink.outline);
}

/// Refinement levels: a plate with a hole. The cells the hole's edge runs through are halved.
fn refine(b: &Board, ink: &Ink) {
    let (centre, radius) = ((120.0_f32, 64.0_f32), 24.0_f32);
    b.fill((30.0, 24.0), (210.0, 104.0), ink.part);
    b.disc(centre, radius, ink.ground);
    b.grid((20.0, 10.0), 10, 5, CELL, ink.grid);
    for j in 0..5 {
        for i in 0..10 {
            let min = (20.0 + i as f32 * CELL, 10.0 + j as f32 * CELL);
            // The edge runs through a cell whose nearest point is inside the hole and whose
            // farthest is outside.
            let near = |c: f32, low: f32| (low - c).max(c - low - CELL).max(0.0);
            let far = |c: f32, low: f32| (c - low).abs().max((c - low - CELL).abs());
            let nearest = near(centre.0, min.0).hypot(near(centre.1, min.1));
            let farthest = far(centre.0, min.0).hypot(far(centre.1, min.1));
            if nearest < radius && farthest > radius {
                b.divide(min, CELL, 1, min, ink.warm);
            }
        }
    }
    b.closed(&[(30.0, 24.0), (210.0, 24.0), (210.0, 104.0), (30.0, 104.0)], 1.6, ink.outline);
    b.ring(centre, radius, 1.6, ink.outline);
}

/// Chordal tolerance: a curved face and the flat triangles that stand for it, far coarser than
/// they are. The tolerance is the most they may lie from it.
fn tolerance(b: &Board, ink: &Ink) {
    let (centre, radius, top, half) = ((120.0, 170.0), 140.0, -std::f32::consts::FRAC_PI_2, 0.8);
    let face = arc(centre, radius, top - half, top + half, 48);
    let (Some(first), Some(last)) = (face.first().copied(), face.last().copied()) else { return };
    let mut body = face.clone();
    body.extend([(last.0, HEIGHT), (first.0, HEIGHT)]);
    b.convex(&body, ink.part);
    b.open(&face, 1.8, ink.outline);
    let chords = arc(centre, radius, top - half, top + half, 2);
    b.open(&chords, 1.8, ink.accent);
    for end in &chords {
        b.disc(*end, 3.0, ink.accent);
    }
    // The largest distance is from the middle of a chord to the face.
    if let (Some(a), Some(c), Some(on_face)) = (chords.first(), chords.get(1), arc(centre, radius, top - half, top + half, 4).get(1)) {
        b.dimension(((a.0 + c.0) / 2.0, (a.1 + c.1) / 2.0), *on_face, ink.warm);
    }
}

/// Every picture, by the name a form gives it.
const PICTURES: [(&str, fn(&Board, &Ink)); 4] =
    [("grid.cell_size", cell_size), ("grid.adapt", adapt), ("grid.refine", refine), ("grid.tolerance", tolerance)];

/// Take room for the picture `name` across the width there is ([`MOST_WIDTH`] at most) and draw
/// it there on its own ground, published as `form:picture:<name>`. A name that is no picture's
/// takes no room.
pub(crate) fn show(ui: &mut Ui, name: &str) {
    let Some((_, draw)) = PICTURES.iter().find(|(n, _)| *n == name) else { return };
    let width = ui.available_width();
    let width = if width.is_finite() { width.clamp(1.0, MOST_WIDTH) } else { MOST_WIDTH };
    let (room, _) = ui.allocate_exact_size(vec2(width, width * HEIGHT / WIDTH), egui::Sense::hover());
    solidcraft_ui_registry::publish_rect(&format!("form:picture:{name}"), room);
    let ink = Ink::of(ui);
    let board = Board { painter: ui.painter().with_clip_rect(room.intersect(ui.clip_rect())), origin: room.min, scale: width / WIDTH };
    board.painter.rect_filled(room, 0.0, ink.ground);
    draw(&board, &ink);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every picture draws in both themes, inside the room it takes; an unknown name takes none.
    #[test]
    fn every_picture_draws_inside_its_room() {
        let ctx = egui::Context::default();
        for dark in [false, true] {
            ctx.set_visuals(if dark { egui::Visuals::dark() } else { egui::Visuals::light() });
            for (name, _) in PICTURES {
                let mut room = Rect::NOTHING;
                let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
                    // The room it takes: the 240 points there are across, at the artboard's proportions.
                    ui.set_max_width(240.0);
                    room = Rect::from_min_size(ui.cursor().min, vec2(240.0, 132.0));
                    show(ui, name);
                    assert!((ui.cursor().min.y - room.bottom()).abs() < ui.spacing().item_spacing.y + 0.5, "{name}: the room taken is not {room:?}");
                });
                out.textures_delta.clear();
                // What the frame draws besides the picture is clipped to the whole screen.
                let drawn = out.shapes.iter().filter(|s| s.clip_rect.is_positive() && room.expand(1.0).contains_rect(s.clip_rect)).count();
                assert!(drawn > 5, "{name}: {drawn} shapes clipped to its room");
            }
        }
        let mut taken = f32::NAN;
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let top = ui.cursor().min.y;
            show(ui, "no.such.picture");
            taken = ui.cursor().min.y - top;
        });
        out.textures_delta.clear();
        assert_eq!(taken, 0.0);
    }

    /// Every picture a form names is drawn here and is a number's, whose row shows it; every picture drawn is named by a form.
    #[test]
    fn the_forms_name_pictures_that_exist() {
        fn named(fields: &[fieldcraft_engine::schema::Field], out: &mut Vec<&'static str>, depth: usize) {
            for f in fields {
                if !f.picture.is_empty() {
                    // A form shows the picture of a field with a row of its own, as every number has.
                    let number = matches!(f.kind, fieldcraft_engine::schema::Kind::Number { .. } | fieldcraft_engine::schema::Kind::Integer { .. });
                    assert!(number, "{}: the form would not show {}", f.key, f.picture);
                    out.push(f.picture);
                }
                if let fieldcraft_engine::schema::Kind::Group(inner) = f.kind
                    && depth < fieldcraft_engine::schema::MAX_DEPTH
                {
                    named(inner, out, depth + 1);
                }
            }
        }
        let mut used = Vec::new();
        for c in fieldcraft_engine::commands() {
            named(c.form.unwrap_or_default(), &mut used, 0);
        }
        for name in &used {
            assert!(PICTURES.iter().any(|(n, _)| n == name), "{name} is no picture");
        }
        for (name, _) in PICTURES {
            assert!(used.contains(&name), "{name} is in no form");
        }
    }
}
