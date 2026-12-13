//! The window's shell around the viewport, as SolidCraft's (`crates/ui-egui/src/shell.rs`): the
//! viewport fills the window below the application bar, and the workspace and ribbon cards, the
//! browser card and the History card are kit `Container` cards drawn over it. Each card records
//! where it was drawn this frame here, so the viewport keeps its overlays and its framing clear of
//! them; egui's layers keep pointer input on the card over the view.

use egui::{Rect, pos2};
use solidcraft_panel_layout::Zone;
use solidcraft_theme::Tokens;
use solidcraft_ui_kit as kit;

/// The History card's docks: along the bottom of the viewport (the default) or under the top
/// cards. The grip in its header drags the bar to the other dock (`timeline` / `panels`);
/// persisted across sessions.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum HistoryDock {
    Top,
    #[default]
    Bottom,
}

/// How much of the window is icons and how much is the agent (Settings › General › Workspace,
/// asked once on the first start). Every mode runs the same commands; only the chrome changes:
/// Icons shows the ribbon and the browser, Mixed adds the agent beside the model, Agentic has no
/// ribbon (the command search stays) and no browser until asked for. A ribbon's buttons always
/// carry their names.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WorkspaceMode {
    Icons,
    #[default]
    Mixed,
    Agentic,
}

impl WorkspaceMode {
    pub const ALL: [WorkspaceMode; 3] = [WorkspaceMode::Icons, WorkspaceMode::Mixed, WorkspaceMode::Agentic];

    pub fn label(self) -> &'static str {
        match self {
            WorkspaceMode::Icons => "Icons",
            WorkspaceMode::Mixed => "Mixed",
            WorkspaceMode::Agentic => "Agentic",
        }
    }

    /// What it shows, in one sentence.
    pub fn about(self) -> &'static str {
        match self {
            WorkspaceMode::Icons => "The ribbon, the browser and the forms. Work the way classic pre-processors do.",
            WorkspaceMode::Mixed => "The ribbon with names, the browser, and the agent beside the model. Click or ask.",
            WorkspaceMode::Agentic => "No ribbon. Describe what you want; the agent runs the commands and shows each step and check.",
        }
    }

    /// Whether the ribbon is drawn. Its buttons always carry their names: a button without one
    /// leaves the user guessing what an icon does.
    pub fn ribbon(self) -> bool {
        match self {
            WorkspaceMode::Icons | WorkspaceMode::Mixed => true,
            WorkspaceMode::Agentic => false,
        }
    }
}

/// The viewport corner a [`LegendAnchor`] measures from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Corner {
    #[default]
    TopLeft,
    TopRight,
    BottomLeft,
    BottomRight,
}

/// Where the results legend sits in the viewport content: the nearest corner and the legend's
/// distance from it in points, so a window resize keeps it in its corner. Remembered per user.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(try_from = "LegendAnchorWire")]
pub struct LegendAnchor {
    pub corner: Corner,
    /// `[dx, dy]` from that corner, each in `0..=`[`LegendAnchor::MAX_OFFSET`].
    pub offset: [f32; 2],
}

/// What `ui.set` and the preferences hold: a corner name alone (the default margin), or a corner with its offset.
#[derive(serde::Deserialize)]
#[serde(untagged)]
enum LegendAnchorWire {
    Corner(Corner),
    Full { corner: Corner, offset: Option<[f32; 2]> },
}

impl TryFrom<LegendAnchorWire> for LegendAnchor {
    type Error = String;

    fn try_from(wire: LegendAnchorWire) -> Result<Self, String> {
        let (corner, offset) = match wire {
            LegendAnchorWire::Corner(corner) => (corner, Self::margin()),
            LegendAnchorWire::Full { corner, offset } => (corner, offset.unwrap_or_else(Self::margin)),
        };
        if offset.iter().any(|v| !v.is_finite() || !(0.0..=Self::MAX_OFFSET).contains(v)) {
            return Err(format!("`legend_anchor` offset must be finite and within 0-{} points", Self::MAX_OFFSET));
        }
        Ok(LegendAnchor { corner, offset })
    }
}

impl Default for LegendAnchor {
    fn default() -> Self {
        LegendAnchor { corner: Corner::TopLeft, offset: Self::margin() }
    }
}

impl LegendAnchor {
    /// The default distance from the corner: the theme's `space_12`.
    fn margin() -> [f32; 2] {
        [Tokens::get().space_12; 2]
    }
    /// The largest offset accepted (a viewport is never wider).
    pub const MAX_OFFSET: f32 = 16384.0;

    /// The anchor that keeps `frame`'s top where it is in `content`: the corner nearest its centre,
    /// measured as the legend of `natural_height` (before its bands are fitted to the room)
    /// would sit from a bottom corner, or from the top corner on that side when that would not fit or
    /// the legend is fitted (its top, not its bottom, is what stays).
    pub fn of(frame: Rect, content: Rect, natural_height: f32) -> Self {
        let natural = Rect::from_min_size(frame.min, egui::vec2(frame.width(), natural_height.max(frame.height())));
        let left = frame.center().x < content.center().x;
        let fitted = frame.height() < natural_height;
        let top = frame.center().y < content.center().y || natural.bottom() > content.bottom() || fitted;
        let corner = match (left, top) {
            (true, true) => Corner::TopLeft,
            (false, true) => Corner::TopRight,
            (true, false) => Corner::BottomLeft,
            (false, false) => Corner::BottomRight,
        };
        let dx = if left { frame.left() - content.left() } else { content.right() - frame.right() };
        let dy = if top { frame.top() - content.top() } else { content.bottom() - natural.bottom() };
        LegendAnchor { corner, offset: [kit::within(dx, 0.0, Self::MAX_OFFSET), kit::within(dy, 0.0, Self::MAX_OFFSET)] }
    }

    /// Where a legend of `size` sits in `content`, kept inside it.
    pub fn place(self, content: Rect, size: egui::Vec2) -> Rect {
        let [dx, dy] = self.offset;
        let (left, top) = match self.corner {
            Corner::TopLeft => (content.left() + dx, content.top() + dy),
            Corner::TopRight => (content.right() - dx - size.x, content.top() + dy),
            Corner::BottomLeft => (content.left() + dx, content.bottom() - dy - size.y),
            Corner::BottomRight => (content.right() - dx - size.x, content.bottom() - dy - size.y),
        };
        let x = left.min(content.right() - size.x).max(content.left());
        let y = top.min(content.bottom() - size.y).max(content.top());
        Rect::from_min_size(pos2(x, y), size)
    }

    /// `frame` moved clear of every `avoid` rectangle (a `gap` apart). Candidates, in order: the
    /// anchored spot; for each obstacle the spot just below it (above it from a bottom corner)
    /// and the other vertical one, then those beside it; each kept inside `content` sideways
    /// and not above its top. The nearest clear one that also ends inside `content` wins, vertical
    /// before sideways; failing that the nearest clear one that starts inside `content` and runs past the bottom (the
    /// caller's band fitting shrinks it). With none clear the anchored spot stays, shrunk the same way.
    fn clear_of(self, frame: Rect, content: Rect, avoid: impl IntoIterator<Item = Rect>, gap: f32) -> Rect {
        let avoid: Vec<Rect> = avoid.into_iter().collect();
        let (size, top) = (frame.size(), matches!(self.corner, Corner::TopLeft | Corner::TopRight));
        let inside = |p: egui::Pos2| {
            let x = kit::within(p.x, content.left(), (content.right() - size.x).max(content.left()));
            Rect::from_min_size(pos2(x, p.y.max(content.top())), size)
        };
        // Strict: a spot exactly `gap` away is clear.
        let overlap = |a: Rect, b: Rect| a.min.x < b.max.x && b.min.x < a.max.x && a.min.y < b.max.y && b.min.y < a.max.y;
        let clear = |c: &Rect| avoid.iter().all(|r| !overlap(r.expand(gap), *c));
        if clear(&frame) {
            return frame;
        }
        let (mut vertical, mut sideways) = (Vec::new(), Vec::new());
        for r in &avoid {
            let (above, below) = (pos2(frame.left(), r.top() - gap - size.y), pos2(frame.left(), r.bottom() + gap));
            vertical.extend(if top { [below, above] } else { [above, below] }.map(inside));
            sideways.extend([pos2(r.left() - gap - size.x, frame.top()), pos2(r.right() + gap, frame.top())].map(inside));
        }
        // Of the clear spots of a kind, the nearest the anchored one (the first of equals).
        let pick = |list: &[Rect], fit: bool| {
            list.iter()
                .copied()
                .filter(|c| clear(c) && (if fit { c.bottom() <= content.bottom() } else { c.top() < content.bottom() }))
                .min_by(|a, b| a.min.distance(frame.min).total_cmp(&b.min.distance(frame.min)))
        };
        pick(&vertical, true).or_else(|| pick(&sideways, true)).or_else(|| pick(&vertical, false)).unwrap_or(frame)
    }

    /// Where a legend of `size` goes in `content` (`view` is the whole viewport): from its corner,
    /// clear of the `avoid` rectangles (the selection bar, short side cards, the compass) and, from a
    /// bottom corner, the navigation bar.
    pub fn frame(self, content: Rect, view: Rect, size: egui::Vec2, avoid: &[Rect], gap: f32) -> Rect {
        let nav = crate::navigation::bar_rect(view, content);
        let bottom = matches!(self.corner, Corner::BottomLeft | Corner::BottomRight);
        self.clear_of(self.place(content, size), content, avoid.iter().copied().chain(bottom.then_some(nav)), gap)
    }
}

/// Zone-keyed exclusion geometry over the viewport this frame. Window state, never saved.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct State {
    /// The cards along the top (the workspace switcher and the ribbon), when they float over the
    /// viewport.
    pub cards: Vec<Rect>,
    /// The dock History stands at ([`UiState::history_dock`](crate::UiState::history_dock)).
    pub history_dock: HistoryDock,
    /// Rightmost edge of docked `Zone::Left` panels, or of the form column in the browser's place
    /// ([`State::record_form_column`]), if any.
    pub left_dock_right: Option<f32>,
    /// Rightmost edge of the `Zone::Left` panels that run down to [`State::column_foot`]: the
    /// view's content starts beside it. A left card as tall as its rows leaves the view the rest
    /// of its column; the right column keeps the compass beside its cards.
    pub left_column_right: Option<f32>,
    /// Leftmost edge of docked `Zone::Right` panels, if any.
    pub right_dock_left: Option<f32>,
    /// Bottommost edge of top-docked chrome (such as top-docked History), if any.
    pub top_dock_bottom: Option<f32>,
    /// Topmost edge of docked `Zone::Bottom` panels, if any.
    pub bottom_dock_top: Option<f32>,
    /// Side cards that cover their rect, not their column: folded ones (their header strip) and
    /// left ones that end above [`State::column_foot`].
    pub short: Vec<Rect>,
    /// Where the side columns end this frame (the panel space's bottom), once the panels are placed.
    pub column_foot: Option<f32>,
    /// Docked persistent panels drawn inside the main window this frame.
    pub docked: Vec<Rect>,
    /// Floating persistent panels drawn inside the main window this frame.
    pub floating: Vec<Rect>,
    /// Transient cards (`app.dialog`, `app.refused`) drawn this frame, in the left column.
    pub transient: Vec<Rect>,
    /// Inside another app: the part of the window its own controls leave uncovered (craft-embed's
    /// `Resize` `clear`). The viewport fills the window, as the host's own view fills its area;
    /// the panels and the viewport's overlays keep inside this. `None`: all of the window.
    pub host: Option<Rect>,
}

impl State {
    /// Forget last frame's geometry; each pass records its zones again. History stays at `dock`.
    pub fn clear(&mut self, dock: HistoryDock) {
        *self = State { history_dock: dock, ..State::default() };
    }

    /// Record one persistent panel rectangle returned by `PanelHost` in the given zone. A `folded`
    /// side card reserves only its header strip, not its column; a left card ending more than a
    /// shell gap above [`State::column_foot`] reserves its rect.
    pub fn set_panel_geometry(&mut self, zone: Zone, rect: Rect, folded: bool) {
        if !rect.is_finite() || !rect.is_positive() {
            return;
        }
        if folded && matches!(zone, Zone::Left | Zone::Right) {
            self.short.push(rect);
            self.docked.push(rect);
            return;
        }
        match zone {
            Zone::Left => {
                self.left_dock_right = Some(self.left_dock_right.map_or(rect.right(), |v| v.max(rect.right())));
                if self.column_foot.is_some_and(|foot| rect.bottom() + kit::SHELL_GAP < foot) {
                    self.short.push(rect);
                } else {
                    self.left_column_right = Some(self.left_column_right.map_or(rect.right(), |v| v.max(rect.right())));
                }
                self.docked.push(rect);
            }
            Zone::Right => {
                self.right_dock_left = Some(self.right_dock_left.map_or(rect.left(), |v| v.min(rect.left())));
                self.docked.push(rect);
            }
            Zone::Bottom => {
                self.bottom_dock_top = Some(self.bottom_dock_top.map_or(rect.top(), |v| v.min(rect.top())));
                self.docked.push(rect);
            }
            Zone::Floating => {
                self.floating.push(rect);
            }
            Zone::Window => {}
        }
    }

    /// Record a top-docked strip (such as `HistoryDock::Top`) above the side columns.
    pub fn record_top_dock(&mut self, rect: Rect) {
        if !rect.is_finite() || !rect.is_positive() {
            return;
        }
        self.top_dock_bottom = Some(self.top_dock_bottom.map_or(rect.bottom(), |v| v.max(rect.bottom())));
        self.docked.push(rect);
    }

    /// Record the left column the transient cards fill in the browser's place: it runs down the
    /// column like a docked left panel, so the view's content starts beside it.
    pub fn record_form_column(&mut self, column: Rect) {
        if !column.is_finite() || !column.is_positive() {
            return;
        }
        let right = column.right();
        self.left_dock_right = Some(self.left_dock_right.map_or(right, |v| v.max(right)));
        self.left_column_right = Some(self.left_column_right.map_or(right, |v| v.max(right)));
    }

    /// Record a transient card (`app.dialog` or `app.refused`) drawn above the viewport.
    pub fn add_transient(&mut self, rect: Rect) {
        if rect.is_finite() && rect.is_positive() {
            self.transient.push(rect);
        }
    }

    /// Every surface over the viewport this frame: the viewport's overlays and framing keep clear.
    pub fn covered(&self) -> impl Iterator<Item = Rect> + '_ {
        self.cards.iter().copied().chain(self.docked.iter().copied()).chain(self.floating.iter().copied()).chain(self.transient.iter().copied())
    }

    /// The vertical slice of `available` below top cards / top-docked history and above bottom-docked history.
    pub fn panel_space(&self, mut available: Rect) -> Rect {
        if let Some(host) = self.host {
            available = available.intersect(host);
        }
        for card in &self.cards {
            available.min.y = kit::within(card.bottom(), available.top(), available.bottom());
        }
        if let Some(top) = self.top_dock_bottom {
            available.min.y = kit::within(top, available.top(), available.bottom());
        }
        if let Some(bottom) = self.bottom_dock_top {
            available.max.y = kit::within(bottom, available.top(), available.bottom());
        }
        available
    }

    /// The top of `top`.. below the short side cards ([`State::short`]) that stand over `column`:
    /// the lowest one's bottom plus `gap`, or `top` when none does.
    pub fn below_short(&self, column: Rect, top: f32, gap: f32) -> f32 {
        self.short.iter().filter(|f| f.intersects(column)).map(|f| f.bottom() + gap).fold(top, f32::max)
    }

    /// The horizontal room `(left_edge, right_edge)` left between left and right docked panels in `available`.
    pub fn side_bounds(&self, available: Rect) -> (f32, f32) {
        let left = self.left_dock_right.map_or(available.left(), |v| kit::within(v, available.left(), available.right()));
        let right = self.right_dock_left.map_or(available.right(), |v| kit::within(v, left, available.right()));
        (left, right)
    }
}

/// The viewport's top corners are rounded concentrically with the cards: the card margin plus
/// the card radius (SolidCraft `shell::corner_radius`).
fn corner_radius() -> f32 {
    Tokens::outset_radius(f32::from(Tokens::get().radius_lg), kit::SHELL_GAP)
}

/// Fill the two concave corners where the application bar flows into the viewport's top edge, so
/// the viewport reads as a rounded surface under the bar (SolidCraft `shell::paint_top_corners`).
pub fn paint_top_corners(painter: &egui::Painter, viewport: Rect, color: egui::Color32) {
    let r = corner_radius().min(viewport.width() / 2.0).min(viewport.height() / 2.0);
    if !(r.is_finite() && r > 0.5) {
        return;
    }
    const STEPS: usize = 32;
    for left in [true, false] {
        let (corner, centre, dir) = if left {
            (viewport.left_top(), pos2(viewport.left() + r, viewport.top() + r), -1.0)
        } else {
            (viewport.right_top(), pos2(viewport.right() - r, viewport.top() + r), 1.0)
        };
        let mut mesh = egui::Mesh::default();
        mesh.colored_vertex(corner, color);
        for i in 0..=STEPS {
            // From the top tangent point round to the side tangent point.
            let a = std::f32::consts::FRAC_PI_2 * i as f32 / STEPS as f32;
            mesh.colored_vertex(pos2(centre.x + dir * r * a.sin(), centre.y - r * a.cos()), color);
        }
        for i in 0..STEPS as u32 {
            mesh.add_triangle(0, i + 1, i + 2);
        }
        painter.add(egui::Shape::mesh(mesh));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::vec2;

    #[test]
    fn the_panel_space_is_below_the_top_cards_and_above_history() {
        let full = Rect::from_min_size(pos2(0.0, 40.0), vec2(1400.0, 860.0));
        let mut s = State::default();
        assert_eq!(s.panel_space(full), full);
        s.cards = vec![Rect::from_min_size(pos2(7.0, 47.0), vec2(90.0, 110.0)), Rect::from_min_size(pos2(104.0, 47.0), vec2(1289.0, 110.0))];
        s.set_panel_geometry(Zone::Bottom, Rect::from_min_max(pos2(7.0, 853.0), pos2(1393.0, 893.0)), false);
        let space = s.panel_space(full);
        assert_eq!((space.top(), space.bottom()), (157.0, 853.0));
        assert_eq!(s.covered().count(), 3);
        // A card squeezed past the window gives an empty space, never a panic.
        s.cards = vec![Rect::from_min_size(pos2(0.0, 2000.0), vec2(10.0, 10.0))];
        assert_eq!(s.panel_space(full).height(), 0.0);
    }

    #[test]
    fn the_legend_anchor_keeps_its_corner_and_stays_inside() {
        let content = Rect::from_min_size(pos2(10.0, 50.0), vec2(1000.0, 600.0));
        let size = vec2(200.0, 100.0);
        assert_eq!(LegendAnchor::default().place(content, size).min, pos2(22.0, 62.0));
        let moved = Rect::from_min_size(pos2(700.0, 500.0), size);
        let anchor = LegendAnchor::of(moved, content, moved.height());
        assert_eq!((anchor.corner, anchor.offset), (Corner::BottomRight, [110.0, 50.0]));
        assert_eq!(anchor.place(content, size), moved);
        let wider = Rect::from_min_size(content.min, vec2(1400.0, 800.0));
        assert_eq!(anchor.place(wider, size).max, pos2(1410.0 - 110.0, 850.0 - 50.0));
        // A window smaller than the legend and offset gives a rectangle at the content's edge, never outside.
        let tiny = Rect::from_min_size(content.min, vec2(100.0, 60.0));
        assert_eq!(anchor.place(tiny, size).min, tiny.min);
    }

    #[test]
    fn a_bottom_legend_with_no_room_above_the_compass_goes_beside_it() {
        let content = Rect::from_min_size(pos2(0.0, 100.0), vec2(1000.0, 406.0));
        let compass = crate::viewport::axis_view_rect(content);
        let anchor = LegendAnchor { corner: Corner::BottomRight, offset: [0.0, 0.0] };
        let nav = crate::navigation::bar_rect(content, content);
        let frame = anchor.frame(content, content, vec2(200.0, 380.0), &[compass], 6.0);
        assert!(!frame.intersects(compass) && !frame.intersects(nav), "{frame:?} over {compass:?} or {nav:?}");
    }

    #[test]
    fn a_later_obstacle_never_pushes_the_legend_back_onto_an_earlier_one() {
        let content = Rect::from_min_max(pos2(0.0, 100.0), pos2(1000.0, 700.0));
        let compass = Rect::from_min_max(pos2(874.0, 110.0), pos2(990.0, 226.0));
        let anchor = LegendAnchor { corner: Corner::BottomRight, offset: [0.0, 0.0] };
        let nav = crate::navigation::bar_rect(content, content);
        let frame = anchor.frame(content, content, vec2(400.0, 446.0), &[compass], 6.0);
        assert!(!frame.intersects(compass) && !frame.intersects(nav), "{frame:?} over {compass:?} or {nav:?}");
    }

    #[test]
    fn with_every_candidate_blocked_the_legend_keeps_its_anchored_spot() {
        let content = Rect::from_min_max(pos2(0.0, 100.0), pos2(1000.0, 700.0));
        let anchor = LegendAnchor { corner: Corner::TopLeft, offset: [12.0, 12.0] };
        let size = vec2(300.0, 200.0);
        let frame = anchor.frame(content, content, size, &[content.expand(500.0)], 6.0);
        assert_eq!(frame, anchor.place(content, size));
    }

    #[test]
    fn the_legend_anchor_reads_a_corner_or_an_offset_and_refuses_hostile_numbers() {
        let read = |v: serde_json::Value| serde_json::from_value::<LegendAnchor>(v);
        assert_eq!(read(serde_json::json!("bottom_right")).map(|a| a.corner).ok(), Some(Corner::BottomRight));
        let a = read(serde_json::json!({"corner": "top_right", "offset": [30.0, 40.0]})).unwrap();
        assert_eq!((a.corner, a.offset), (Corner::TopRight, [30.0, 40.0]));
        assert!(read(serde_json::json!({"corner": "top_right", "offset": [-1.0, 0.0]})).is_err());
        assert!(read(serde_json::json!({"corner": "top_right", "offset": [1e30, 0.0]})).is_err());
        assert!(read(serde_json::json!("middle")).is_err());
    }

    #[test]
    fn with_history_at_the_top_the_panel_space_is_below_it() {
        let full = Rect::from_min_size(pos2(0.0, 40.0), vec2(1400.0, 860.0));
        let mut s = State::default();
        s.clear(HistoryDock::Top);
        s.cards = vec![Rect::from_min_size(pos2(104.0, 47.0), vec2(1289.0, 110.0))];
        s.record_top_dock(Rect::from_min_max(pos2(7.0, 164.0), pos2(1393.0, 204.0)));
        let space = s.panel_space(full);
        assert_eq!((space.top(), space.bottom()), (204.0, 900.0));
    }
}
